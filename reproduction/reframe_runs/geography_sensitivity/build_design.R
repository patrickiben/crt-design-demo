#!/usr/bin/env Rscript
# Run from the package root. No study input or earlier analysis is overwritten.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L,args[1]%in%c("54","57"),args[2]%in%c("qualify","production"))
n_target <- as.integer(args[1]); mode <- args[2]
root <- normalizePath("."); home <- file.path(root,"reframe_runs/geography_sensitivity")
out <- Sys.getenv("GEO54_OUT",home)
work <- file.path(out,paste0("build",n_target)); dir.create(work,recursive=TRUE,showWarnings=FALSE)
original <- file.path(root,"cache")
pr <- readRDS(file.path(original,"map_pr_uganda.rds"))
frozen <- read.csv(file.path(root,"data/map_uganda_sites_frozen_20260905.csv"))
height <- readRDS(file.path(original,"map_elev.rds"))
ids <- c(5697724,5697974,5698224,5698474,5698724,5698974)
removed <- match(ids,as.numeric(pr$site_id))
stopifnot(!anyNA(removed),nrow(frozen)==57L,length(height)==57L,
          identical(as.numeric(height),frozen$elevation_m*1),
          all(grepl("Deletions of pfhrp2",pr$citation1[removed],fixed=TRUE)),
          setequal(which(grepl("Deletions of pfhrp2",pr$citation1,fixed=TRUE)),removed))
key <- function(la,lo) paste(round(la,3),round(lo,3))
missing <- unique(key(pr$latitude[removed],pr$longitude[removed]))
matched <- key(frozen$lat,frozen$lon) %in% missing
stopifnot(length(missing)==3L,setequal(frozen$site[matched],c(8L,33L,50L)))
wanzirah <- grepl("mind the gap",pr$citation1,ignore.case=TRUE)
if (n_target==54L) {
  retained <- pr[-removed,,drop=FALSE]
  stopifnot(nrow(retained)==nrow(pr)-6L,sum(grepl("mind the gap",retained$citation1,ignore.case=TRUE))==sum(wanzirah))
  saveRDS(retained,file.path(work,"map_pr_uganda.rds"))
  saveRDS(height[!matched],file.path(work,"map_elev.rds"))
} else {
  stopifnot(file.copy(file.path(original,c("map_pr_uganda.rds","map_elev.rds")),work,overwrite=TRUE))
}
selected <- if(n_target==54L) !matched else rep(TRUE,nrow(frozen))
write.csv(data.frame(new_site=seq_len(n_target),frozen[selected,]),file.path(work,"coordinates.csv"),row.names=FALSE)
Sys.setenv(CCR_CACHE=work,CCR_OUT=work,CCR_FIGS=work,CCR_PG_SPACE="km",NNULL="1000",NSPLIT="50")
src <- file.path(root,"supporting/PROPOSED_design_selection_MAP.R")
expressions <- parse(src,keep.source=TRUE); lines <- attr(expressions,"srcref")
engine <- new.env(parent=globalenv())
tracer <- new.env(parent=emptyenv()); tracer$attempts <- list()
trace_calls <- function(fun) {
    force(fun)
    function(idx,m,method,jit=0) {
        lab <- fun(idx,m,method,jit)
        tracer$attempts[[length(tracer$attempts)+1L]] <- data.frame(
            method=method,k=2L*m,stratum=engine$gd$county[idx[1L]],
            jitter=jit,clusters_obtained=length(unique(lab)),minimum_cluster=min(table(lab)))
        lab
    }
}
for(i in seq_along(expressions)){
  last <- as.integer(lines[[i]])[3]
  if(mode=="qualify" && last>224L)break
  if(last>261L)break # scoring complete; original plots do not participate in the numerical analysis
  eval(expressions[[i]],envir=engine)
  if(last==203L) engine$cluster_one <- trace_calls(engine$cluster_one)
  if(last==214L){
    cfgs <- engine$clusterings
    stopifnot(all(vapply(cfgs,function(c) length(c$cl)==n_target && length(unique(c$cl))==c$k && min(table(c$cl))>=2,logical(1))))
    ref <- if(n_target==57L) read.csv(file.path(root,"bmc_reproduction/cluster_labels.csv")) else read.csv(file.path(home,"partition_labels_54.csv"))
    stopifnot(setequal(unique(paste(ref$method,ref$k)),vapply(cfgs,function(z)paste(z$method,z$k),"")))
    for(g in seq_along(cfgs)) {
        cfg<-cfgs[[g]]; members<-ref[ref$method==cfg$method & ref$k==cfg$k,]
        stopifnot(identical(members$site,seq_len(n_target)))
        lab<-members$cluster
        map<-lab[match(seq_len(cfg$k),cfg$cl)]
        stopifnot(!anyNA(map),!anyDuplicated(map),all(map[cfg$cl]==lab),
                  setequal(map[cfg$s1],cfg$s1),setequal(map[cfg$s3],cfg$s3))
        cfgs[[g]]$cl<-map[cfg$cl]
    }
    engine$clusterings<-cfgs
    trials<-do.call(rbind,tracer$attempts)
    groups<-split(trials,interaction(trials[c("method","k")],drop=TRUE))
    realized<-do.call(rbind,lapply(groups,function(d) {
       lo<-d[d$stratum==1,];hi<-d[d$stratum==3,]
       stopifnot(nrow(lo)==nrow(hi),all(lo$jitter==hi$jitter))
       ok<-pmin(lo$minimum_cluster,hi$minimum_cluster)>=2 & lo$clusters_obtained==d$k[1]/2 & hi$clusters_obtained==d$k[1]/2
       data.frame(method=d$method[1],k=d$k[1],attempts=nrow(lo),best_joint_minimum=max(pmin(lo$minimum_cluster,hi$minimum_cluster)),accepted=any(ok))
    }))
    stopifnot(nrow(realized)==15L,sum(realized$accepted)==length(cfgs),all(realized$attempts[!realized$accepted]==80L))
    write.csv(trials,file.path(work,"partition_attempts.csv"),row.names=FALSE)
    write.csv(realized,file.path(work,"partition_feasibility.csv"),row.names=FALSE)
    labs <- do.call(rbind,lapply(cfgs,function(cfg)data.frame(method=cfg$method,k=cfg$k,site=seq_len(n_target),cluster=as.integer(cfg$cl))))
    write.csv(labs,file.path(work,"refitted_partitions.csv"),row.names=FALSE)
    stopifnot(identical(as.double(engine$gd$village_lat),frozen$lat[selected]),identical(as.double(engine$gd$village_long),frozen$lon[selected]),
              isTRUE(all.equal(as.double(engine$gd$hhDensity),frozen$examined[selected]*1)),
              isTRUE(all.equal(as.double(engine$gd$mrate_5)/100,frozen$prevalence[selected])),
              identical(as.double(engine$gd$elevation),frozen$elevation_m[selected]*1))
  }
}
if(mode=="qualify"){
  start <- proc.time()
  ans <- t(vapply(seq_len(16),function(i){
    cfg <- engine$clusterings[[sample(length(engine$clusterings),1)]]
    tr <- engine$rand_split(cfg)
    x <- engine$build_df(cfg$cl,tr)
    stopifnot(all(table(x$arm)>0),all(table(cfg$cl)>=2))
    as.double(suppressWarnings(engine$score_design(x)))
  },numeric(10)))
  colnames(ans)<-engine$METRICS
  stopifnot(all(is.finite(ans[,c("balance","contam_auc","mobility_auc_leakage")])),all(colSums(is.finite(ans))>=1))
  write.csv(ans,file.path(work,"qualified_16_native_metrics.csv"),row.names=FALSE)
  cat("Timing for 16 complete native null scoring calls\n");print(proc.time()-start)
} else {
  stopifnot(nrow(engine$results_full)>0 && nrow(engine$results_dedup)>0)
  saveRDS(engine$results_full,file.path(work,"ds_results.rds"))
  write.csv(data.frame(metric=engine$d_cols,weight=as.double(engine$wmet)),file.path(work,"composite_weights.csv"),row.names=FALSE)
  write.csv(data.frame(metric=engine$METRICS,mean=engine$naive_means,sd=engine$naive_sds,complete=colSums(is.finite(engine$null_mat))),file.path(work,"null_standardization.csv"),row.names=FALSE)
}
cat("Site count",n_target,"; examined",sum(engine$gd$hhDensity),"; site strata",as.integer(table(engine$gd$county)),"; admitted partitions",length(engine$clusterings),"\n")
