suppressWarnings(suppressMessages(library(cluster)))
gd <- readRDS(file.path(Sys.getenv("CCR_CACHE", "cache"), "ds_foundation.rds"))$gd; n <- nrow(gd)
feat <- scale(as.matrix(gd[,c("village_long","village_lat")]))
strat1 <- which(gd$county==1L); strat3 <- which(gd$county==3L)
spectral_cluster <- function(X,k){ D<-as.matrix(dist(X)); sig<-median(D[D>0]); W<-exp(-D^2/(2*sig^2)); diag(W)<-0
  deg<-rowSums(W); Dm<-diag(1/sqrt(deg+1e-9)); Ln<-diag(nrow(W))-Dm%*%W%*%Dm
  ev<-eigen(Ln,symmetric=TRUE); U<-ev$vectors[,order(ev$values)[1:k],drop=FALSE]; U<-U/sqrt(rowSums(U^2)+1e-9)
  kmeans(U,k,nstart=10,iter.max=50)$cluster }
cluster_one <- function(idx,m,method,jit=0){ X<-feat[idx,,drop=FALSE]; if(jit>0) X<-X+matrix(rnorm(length(X),0,jit),nrow(X))
  if(method=="Ward") cutree(hclust(dist(X),"ward.D2"),m)
  else if(method=="AvgLink") cutree(hclust(dist(X),"average"),m)
  else if(method=="CLARA") pam(X,m)$clustering
  else if(method=="Kmeans") kmeans(X,m,nstart=10,iter.max=50)$cluster
  else tryCatch(spectral_cluster(X,m),error=function(e) kmeans(X,m,nstart=5)$cluster) }
try_cfg <- function(method,m,use_jit){
  for(att in 1:80){ jit <- if(att==1 || !use_jit) 0 else 0.03
    c1<-cluster_one(strat1,m,method,jit); c3<-cluster_one(strat3,m,method,jit)
    if(length(unique(c1))==m && length(unique(c3))==m && min(table(c1))>=2 && min(table(c3))>=2)
      return(list(att=att,jit=jit,s1=sort(as.integer(table(c1))),s3=sort(as.integer(table(c3))))) }
  NULL }
set.seed(20260614)
cat("engine rule (jittered restarts, up to 80 attempts):\n")
for(method in c("Ward","AvgLink","CLARA","Kmeans","Spectral")) for(m in c(4,6,8)){
  r <- try_cfg(method,m,TRUE)
  cat(sprintf("  %-8s K=%-2d  %s\n", method, 2*m,
    if(is.null(r)) "NO admissible config in 80 attempts" else
    sprintf("found on attempt %2d (jitter %s); sizes %s | %s", r$att, ifelse(r$jit>0,"ON","off"),
            paste(r$s1,collapse=","), paste(r$s3,collapse=","))))
}
set.seed(20260614)
cat("\nsame loop with the coordinate jitter DISABLED (random restarts only):\n")
for(method in c("Kmeans","Spectral")) for(m in c(4,6,8)){
  r <- try_cfg(method,m,FALSE)
  cat(sprintf("  %-8s K=%-2d  %s\n", method, 2*m,
    if(is.null(r)) "NO admissible config in 80 attempts" else sprintf("found on attempt %2d; sizes %s | %s", r$att, paste(r$s1,collapse=","), paste(r$s3,collapse=","))))
}

# ------------------------------------------------------------------------------
# PROPOSED_admissibility_check_MAP.R  (2026-09-07)
# Written to answer a direct challenge: how can Spectral clustering be admissible
# at K=12 and K=16 when a single deterministic fit leaves singleton clusters?
#
# The answer is the engine's restart loop. A one-seed fit of Spectral K=12 leaves
# one singleton in the northern stratum and K=16 leaves three across the two, so a
# deterministic reading of the method is inadmissible. The engine retries up to 80
# times per method-by-resolution combination, adding Gaussian jitter of SD 0.03 in
# STANDARDIZED coordinate units from the second attempt on, and keeps the first
# partition in which both strata yield exactly K/2 clusters with a minimum cluster
# size of 2. Under that rule Spectral reaches an admissible partition at K=12 on
# attempt 3 and at K=16 on attempt 5; with the jitter disabled and only random
# restarts, on attempts 3 and 19. So the jitter accelerates the search but is not
# what makes those resolutions admissible.
#
# The output of this script is the evidence for the two disclosure sentences added
# to the clustering subsection of the manuscript and to Supplement S3.2 on
# 2026-09-07. Run it from the package root with the cache present.
# ------------------------------------------------------------------------------
