#!/usr/bin/env Rscript
# Run from reframe_runs/stronger_designs/.
n_batches <- 50L; size <- 200L; workers <- 6L
own <- getwd()
setwd("../crossover_check")
# Reuse the exact qualified preparation and native outcome/estimate engine.
q <- readLines("run.R"); lo<-grep("^pkg <-",q);hi<-grep("^# Verify the C",q)-1
stopifnot(length(lo)==1,length(hi)==1)
eval(parse(text=q[lo:hi]))
setwd(own)
Rcpp::sourceCpp("search.cpp")
dd <- log(.5); cc <- .35
site_weights <- function(a) {
    r <- qr.resid(qr(site_X),a)
    sweep(r,2,colSums(r*r),"/")
}
calc <- function(a) {
    ex <- a*(C$G%*%(1-a))+(1-a)*(C$G%*%a)
    s <- 1-exp(-ex/C$kappa); w <- site_weights(a)
    coef <- colSums(w*(a+cc*s*(1-2*a)))*dd
    list(E=ex,s=s,w=w,bias=coef-dd,
         balance=apply(a,2,S$bal_score),mean_exposure=colMeans(s))
}
candidate_seeds <- c(20260610,101,202,303,404,505,606,707)
res <- list()
for(seed in candidate_seeds) {
    if (seed==20260610) a <- S$A else {
        set.seed(seed)
        a <- vapply(seq_len(S$POOL),function(.) S$rand_alloc(),integer(n))
    }
    f <- calc(a); raw_flux <- 2*colSums(a*(C$G%*%(1-a)))
    raw <- head(order(rank(f$balance)+rank(raw_flux)),40)
    if (seed==20260610) stopifnot(identical(raw,S$CRR_pool))
    satrank <- head(order(rank(f$balance)+rank(f$mean_exposure)),40)
    satonly <- head(order(f$mean_exposure),40)
    candidate_sets <- list(raw=a[,raw],saturated=a[,satrank],exposure_only=a[,satonly])
    optimized <- improve_allocations(candidate_sets$raw,C$G,S$covmat,as.integer(S$v$strat))
    candidate_sets$local_search <- optimized
    sums <- lapply(candidate_sets,calc)
    stopifnot(all(sums$local_search$mean_exposure<=sums$raw$mean_exposure+1e-10),
              all(sums$local_search$balance<=sums$raw$balance+1e-10),
              all(rowsum(optimized,S$v$strat)==rowsum(candidate_sets$raw,S$v$strat)))
    for(nm in names(sums)){
        z <- sums[[nm]]
        aa <- candidate_sets[[nm]]
        res[[length(res)+1L]] <- data.frame(seed=seed,design=nm,starts=ncol(aa),
                    distinct=nrow(unique(t(aa))),mean_balance=mean(z$balance),
                    mean_exposure=mean(z$mean_exposure),fair_noise_free_bias=mean(z$bias))
    }
    if(seed==20260610) original <- candidate_sets
}
write.csv(do.call(rbind,res),"candidate_search.csv",row.names=FALSE)
new <- do.call(cbind,original[c("saturated","exposure_only","local_search")])
cx <- calc(new);start <- ncol(arm)
A2 <- cbind(arm,new); W2<-cbind(weights,cx$w); e2<-cbind(invE,1/cx$E); s2<-cbind(sat,cx$s)
pools <- pool[c("SR","CRR","SR-cluster","SR-K8","FULL")]
for(i in seq_len(3)) pools[[c("saturated","exposure_only","local_search")[i]]] <- start+(i-1)*40+1:40
cdfs <- lapply(pools,function(x) seq_along(x)/length(x))
run <- function(j){
    s <- (j-1)%%3+1; id <- (j-1)%/%3+1
    set.seed(603000L+1000L*s+id)
    loss <- run_batch(size,A2,W2,e2,s2,C$G,roots[[s]],b,n_orig,n_distinct,pools,cdfs,.35)
    bias <- attr(loss,"bias")
    data.frame(structure=structures[s],batch=id,design=names(pools),
         mse=colMeans(loss[,,1,2]),bias=colMeans(bias[,,1,2]))
}
out <- do.call(rbind,parallel::mclapply(seq_len(3*n_batches),run,mc.cores=workers,mc.set.seed=FALSE))
write.csv(out,"outcome_batches.csv",row.names=FALSE)
summary <- do.call(rbind,lapply(split(out,interaction(out$structure,out$design)),function(x)
 data.frame(structure=x$structure[1],design=x$design[1],rmse=sqrt(mean(x$mse)),bias=mean(x$bias),
 mcse_rmse=sd(x$mse)/(2*sqrt(mean(x$mse))*sqrt(n_batches)),mcse_bias=sd(x$bias)/sqrt(n_batches))))
write.csv(summary,"direct_results.csv",row.names=FALSE)
print(summary,row.names=FALSE,digits=4)
