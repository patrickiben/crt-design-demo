# Refit published scenarios and retain empirical Monte Carlo error for RMSE.
# The original cell returns its unchanged result and the replicate matrix used in it.
args <- commandArgs(TRUE)
stopifnot(length(args)>=3L)
group <- args[1]; out <- normalizePath(args[2],mustWork=FALSE); workers <- as.integer(args[3])
root <- normalizePath(Sys.getenv("PKG","."))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,group),showWarnings=FALSE)
setwd(root)
site <- startsWith(group,"site")
legacy <- group=="af44"
spatial <- grepl("10|50",group)
km <- if (spatial) sub(".*-","",group) else "NA"
subset <- if(spatial) "spatial" else if(site) "all" else sub("cluster-","",group,fixed=TRUE)
nrep <- if(site) 1000L else 1500L
Sys.setenv(CCR_CACHE=file.path(root,"cache"),CCR_OUT=tempdir(),NREP=nrep,CCR_CORES=1,
           CCR_VARSTRUCT=if(spatial) "spatial" else if(site) "iid" else "site",CCR_CELLS=subset,CCR_RANGE_KM=km)
source_name <- if(legacy) "supporting/PROPOSED_icc_objectives_MAP.R" else if(site && !spatial) "supporting/PROPOSED_icc_site_MAP.R" else if(site) "reframe_runs/step2/icc_site_step2.R" else "reframe_runs/step4/icc_objectives_step4.R"
refname <- if(legacy || (site && !spatial)) sub("\\.R$",".csv",source_name) else if(site) sprintf("reframe_runs/step2/out/step2_site_spatial_spatial_range%s_nrep1000.csv",km) else sprintf("reframe_runs/step4/out/step4_cluster_%s_%s_range%s_nrep1500.csv",if(spatial)"spatial" else "site",subset,if(spatial)km else "none")
stopifnot(file.exists(refname))
ref <- read.csv(refname)
if(!legacy && !site) {
  source("bmc_reproduction/published_step4.R")
  e <- step4_engine(root,omit_glmm=TRUE,setup_only=TRUE)
} else {
  ex <- parse(source_name); cutoff <- which(vapply(ex,function(x) is.call(x) && identical(x[[1]],quote(`<-`)) && identical(x[[2]],quote(res)),logical(1)))
  stopifnot(length(cutoff)==1L)
  e <- new.env(parent=globalenv())
  for(i in seq_len(cutoff-1L)) eval(ex[[i]],e)
}
# Only site-level least squares is reported for these scenarios.
# Preserve the complete-case filter of the historical binomial fit.
if (site && Sys.getenv("MCSE_FULL_SITE","0")!="1") e$glmer <- function(...) NULL
g <- e$grid
stopifnot(nrow(g)==nrow(ref),all(g$est==ref$estimator),all(round(g$delta,4)==ref$delta),all(g$c==ref$c))
if(site) stopifnot(all(g$design==ref$design)) else stopifnot(all(g$pool==ref$pool))
# Keep the estimators, simulated trial data and all RNG calls of the chosen source.
fn <- e$cell; b <- body(fn); j <- length(b)
stopifnot(identical(b[[j]][[1]],quote(data.frame)))
b[[j]] <- substitute(list(original=VALUE,replicates=M),list(VALUE=b[[j]])); body(fn)<-b
rows <- if(legacy) which(g$est=="adjusted" & g$delta!=0) else if(site) which(ref$icc==0.05) else seq_len(nrow(g))
if(length(args)>3L && args[4]!="all") rows <- intersect(rows,as.integer(strsplit(args[4],",",fixed=TRUE)[[1]]))
stopifnot(length(rows)>0, workers>=1)
run <- function(i) {
  path <- file.path(out,group,sprintf("%04i.csv",i))
  if(file.exists(path)) return(i)
  t0 <- proc.time()[3]
  z <- if(site) with(g[i,],fn(design,est,delta,c,sigma,nrep,seed)) else with(g[i,],fn(pool,est,delta,c,tau,nrep,seed))
  d <- g$delta[i]; M <- z$replicates
  families <- if(site) list(lm=12:15) else if(legacy) list(binom=1:4,glmm=5:8) else list(cl=9:12,anc=13:16)
  ans <- lapply(names(families),function(k) {
    cc <- families[[k]]; ok<-complete.cases(M[,cc,drop=FALSE]); if(site) ok<-ok & complete.cases(M[,1:7])
    X<-M[ok,cc,drop=FALSE]; n<-nrow(X);stopifnot(n>1L)
    er<-X[,1]-d; cov<-sum(X[,2]<=d & d<=X[,3]);rej<-sum(X[,4]<.05)
    v<-c(mean(er),sqrt(mean(er^2)),cov/n,rej/n,n)
    fields<-c(if(k=="binom") c("bias","rmse") else paste(c("bias","rmse"),k,sep="_"),paste(c("cover","reject","n"),k,sep="_"))
    stopifnot(isTRUE(all.equal(unname(as.numeric(ref[i,fields])),round(v,4),tolerance=1e-14)))
    data.frame(source=refname,row=i,source_program=source_name,seed=g$seed[i],design=if(site)g$design[i] else g$pool[i],
      analysis=g$est[i],fit=k,icc=ref$icc[i],c=g$c[i],delta=d,attempted=nrep,successful=n,
      bias=v[1],rmse=v[2],coverage=cov/n,rejection=rej/n,covered=cov,rejected=rej,
      mcse_bias=sd(er)/sqrt(n),mcse_rmse=sd(er^2)/(2*v[2]*sqrt(n)),
      mcse_coverage=sqrt((cov/n)*(1-cov/n)/n),mcse_rejection=sqrt((rej/n)*(1-rej/n)/n),
      mean_error_cubed=mean(er^3),mean_error_fourth=mean(er^4))
  })
  answer <- do.call(rbind,ans)
  if(!legacy && !site) {
    # Joint delta method for the two estimates, allowing different successful subsets.
    influences <- lapply(c("cl","anc"),function(k) {
      block<-M[,families[[k]],drop=FALSE]; ok<-complete.cases(block)
      err<-block[ok,1]-d; loss<-err^2; r<-sqrt(mean(loss))
      z<-numeric(nrow(M)); z[ok]<-(loss-mean(loss))/(2*r*mean(ok)); z
    })
    answer$rmse_two_stage_minus_ancova <- answer$rmse[1]-answer$rmse[2]
    answer$mcse_paired_rmse_gap <- sd(influences[[1]]-influences[[2]])/sqrt(nrow(M))
  }
  tmp<-tempfile(pattern="completed-",tmpdir=dirname(path))
  write.csv(answer,tmp,row.names=FALSE)
  if (file.exists(path)) {
    stopifnot(identical(readLines(tmp),readLines(path)));unlink(tmp)
  } else stopifnot(file.rename(tmp,path))
  cat(sprintf("row %s %d seed %d finished in %.2f seconds\n",group,i,g$seed[i],proc.time()[3]-t0))
  i
}
ret<-parallel::mclapply(rows,run,mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(ret,is.numeric,logical(1))))
