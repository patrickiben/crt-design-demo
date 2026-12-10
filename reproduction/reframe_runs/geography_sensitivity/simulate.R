#!/usr/bin/env Rscript
# Run from the package root. The 57-location control uses the frozen cache
# and must recover all saved benchmark batches within round-trip CSV accuracy.
argv <- commandArgs(trailingOnly=TRUE)
stopifnot(length(argv)==5)
n_target <- as.integer(argv[1]); mode <- match.arg(argv[2],c("benchmark","production"))
B <- as.integer(argv[3]); m <- as.integer(argv[4]); workers <- as.integer(argv[5])
stopifnot(n_target%in%c(54,57),B>=2L,m>=1L,workers>=1L,n_target==54L || mode=="benchmark")
root <- normalizePath("."); parent <- file.path(root,"reframe_runs"); out <- Sys.getenv("GEO54_OUT",file.path(parent,"geography_sensitivity"))
cache <- if(n_target==57L)file.path(root,"cache") else file.path(out,"build54")
Sys.setenv(CCR_CACHE=cache,CCR_OUT=tempdir(),CCR_VARSTRUCT="site",CCR_RANGE_KM="10",VECLIB_MAXIMUM_THREADS="1")
Rcpp::sourceCpp(file.path(parent,"crossover_check/direct.cpp"),verbose=FALSE)
load_setup <- function(path,marker,site=FALSE) {
  s <- readLines(path); end <- which(startsWith(s,marker)); stopifnot(length(end)==1L)
  s <- s[seq_len(end-1L)]
  if (site) {
    check <- which(s=="n <- nrow(v); stopifnot(n == 57)");stopifnot(length(check)==1L)
    s[check]<-"n <- nrow(v); stopifnot(n == n_target)"
  }
  E<-new.env(parent=globalenv());eval(parse(text=s),E);E
}
S <- load_setup(file.path(parent,"step2/icc_site_step2.R"),"logit <- function",site=TRUE)
C <- load_setup(file.path(parent,"step4/icc_objectives_step4.R"),"simulate_outcomes <- function")
v<-C$v;n<-nrow(v); b<-qlogis(v$p0); n_orig<-as.integer(v$N)
stopifnot(n==n_target,all(v$N==S$v$N),max(abs(C$G-S$G))<1e-8,max(abs(v$p0-S$v$p0))<1e-12,
          identical(v$lat,S$v$lat),identical(v$lon,S$v$lon),
          identical(as.integer(factor(v$strat)),as.integer(factor(S$v$strat))))
n_distinct <- n_orig
if(n==57){
  n_distinct[c(8,50,33)] <- n_orig[c(8,50,33)]/2L
  stopifnot(sum(n_orig)==13797L,sum(n_distinct)==10281L)
} else {
  stopifnot(sum(n_orig)==6765L,identical(as.integer(table(v$strat)),c(27L,27L)))
}
stopifnot(all(lengths(C$pools)>0),length(C$pools)==9L)
# Reuse the qualified allocation contrasts, mixture probabilities, covariance
# construction and trial reference checks verbatim. Guard the section boundaries.
original<-readLines(file.path(parent,"crossover_check/run.R"))
section<-function(first,after) {
  a<-which(startsWith(original,first));z<-which(startsWith(original,after))
  stopifnot(length(a)==1L,length(z)==1L,a<z);original[a:(z-1)]
}
eval(parse(text=section("arm <- unname","n_orig <- as.integer")),envir=.GlobalEnv)
eval(parse(text=section("sigma <- sqrt","if (mode==\"validation\")")),envir=.GlobalEnv)
stopifnot(all(is.finite(weights)))
# Check every actual cluster membership against each independently saved refit
# before assigning its outcome. Labels are arbitrary.
labelpath <- if(n==57)file.path(root,"bmc_reproduction/cluster_labels.csv") else file.path(cache,"refitted_partitions.csv")
labs <- read.csv(labelpath)
for(p in unique(C$part)) {
  jj <- which(C$part==p)
  labels <- labs[paste(labs$method,labs$k)==p,]
  stopifnot(identical(labels$site,seq_len(n)))
  ref <- labels$cluster
  stopifnot(all(outer(ref,ref,"==")==outer(C$CL[,jj[1]],C$CL[,jj[1]],"==")))
  for(j in jj)stopifnot(all(tapply(C$A_ds[,j],ref,function(a) length(unique(a))==1)))
}
sizes <- data.frame(design=names(pool),candidates=lengths(pool))
write.csv(sizes,file.path(out,paste0("pools",n,".csv")),row.names=FALSE)
ri<-upper.tri(C$G); ww<-C$G[ri]; top<-sort(ww,decreasing=TRUE)
ix <- which(ri,arr.ind=TRUE); to <- ix[order(-ww)[1:5],,drop=FALSE]
cat("Unordered pairs",length(ww),"top five share",sum(top[1:5])/sum(ww),"site count",length(unique(as.vector(to))),"max km",max(C$D[to]),"\n")
if(n==54) {
  pooltable <- do.call(rbind,lapply(names(C$pools),function(p){
    jj <- C$pools[[p]]
    w <- diff(c(0,cdf[[p]]))
    data.frame(design=p,candidate=jj,partition=C$part[jj],allocation=C$rf$scheme_sig[jj],probability=w)
  }))
  write.csv(pooltable,file.path(out,"cluster_pool_memberships.csv"),row.names=FALSE)
  write.csv(data.frame(candidate=seq_len(ncol(S$A)),balance=S$bal_vec,flux=S$contam_vec,
         simple=TRUE,balance_only=seq_len(ncol(S$A))%in%S$CR_pool,
         balance_and_low_flux=seq_len(ncol(S$A))%in%S$CRR_pool,
         allocation=apply(S$A,2,function(a) paste(which(a==1L),collapse="_"))),
         gzfile(file.path(out,"site_pool_memberships.csv.gz")),row.names=FALSE)
  write.csv(data.frame(pairs=length(ww),top5_share=sum(top[1:5])/sum(ww),top5_sites=length(unique(as.vector(to))),
         top5_max_km=max(C$D[to]),count=n,observations=sum(n_orig)),file.path(out,"geometry54.csv"),row.names=FALSE)
}
grid<-seq(0,.4,by=.025);design<-names(pool)
# Select the original batch implementation. n_orig == n_distinct on the
# 54-site input, so the C++ routine reuses a single exact binomial draw.
batch_size<-m; batches<-B
eval(parse(text=section("one_batch <- function","tasks <- expand.grid")),envir=.GlobalEnv)
batchfun<-one_batch
if(n==54){
  body_text<-deparse(body(one_batch),width.cutoff=400)
  seed_line<-grep("seed <- 400000L",body_text,fixed=TRUE);stopifnot(length(seed_line)==1)
  body_text[seed_line]<-sub("400000L","1100000L",body_text[seed_line],fixed=TRUE)
  body(batchfun)<-parse(text=body_text)[[1L]]
}
tasks<-expand.grid(s=seq_along(structures),batch=seq_len(B))
start<-proc.time()
parts<-parallel::mclapply(seq_len(nrow(tasks)),function(i) batchfun(as.list(tasks[i,])),
                          mc.cores=workers,mc.set.seed=FALSE)
stopifnot(all(vapply(parts,is.data.frame,logical(1))))
dat<-do.call(rbind,parts)
if(n==54){
  pr<-dat[dat$denom=="original",]; dup<-dat[dat$denom=="distinct_children",]
  stopifnot(identical(pr$mse,dup$mse),identical(pr$bias,dup$bias))
  dat<-pr;dat$denom<-"retained_examinations"
} else {
  ref<-read.csv(file.path(parent,"crossover_check/benchmark_batches.csv.gz"))
  stopifnot(m==30L,B==4L,identical(dat[c("design","denom","structure")], ref[c("design","denom","structure")]),
            max(abs(dat$strength-ref$strength))<1e-14,all(dat$seed==ref$seed),all(dat$batch==ref$batch),
            max(abs(dat$mse-ref$mse))<1e-14,max(abs(dat$bias-ref$bias))<1e-14)
  cat("Independent source replay of all stored 57-site benchmark cell, batch and structure values matches.\n")
}
name<-paste0(mode,n,"_batches.csv.gz")
write.csv(dat,gzfile(file.path(out,name)),row.names=FALSE)
cat("Draw pairs per independent batch",m,"batches per structure",B,"workers",workers,"structures",length(structures),"designs",length(design),"strengths",length(grid),"\n")
print(proc.time()-start)
