#!/usr/bin/env Rscript
# Usage from this directory: Rscript --vanilla direct.R <draw 0..8> <pairs per field>
args <- commandArgs(TRUE)
i <- as.integer(args[1]); reps <- as.integer(args[2]);stopifnot(i %in% 0:8,reps>=2)
source("inputs.R");I <- get_inputs(i);list2env(I,environment())
dir.create("results",showWarnings=FALSE)
Rcpp::sourceCpp("../crossover_check/direct.cpp",cacheDir=file.path(tempdir(),"rcpp"))
grid <- seq(0,.4,.025)
main <- intersect(c("SR","CR","CRR",names(C$pools)),names(pool))
prefix <- if(reps<2000) "pilot" else "seed"
emit <- function(x,what) write.csv(x,sprintf("results/%s_%02d_%s.csv",prefix,i,what),row.names=FALSE)
# Exact over finite allocation pools; no outcome Monte Carlo uncertainty.
stats <- lapply(names(pool),function(nm) {
    ix <-pool[[nm]]; p <- diff(c(0,cdf[[nm]]))
    tilt <- .35*colSums(weights[,ix,drop=FALSE]*disp[,ix,drop=FALSE])
    slope <- .35*log(.5)*colSums(weights[,ix,drop=FALSE]*sat[,ix,drop=FALSE]*(1-2*arm[,ix,drop=FALSE]))
    data.frame(draw=i,design=nm,size=length(ix),mean_exposure=sum(p*colMeans(sat[,ix,drop=FALSE])),
               tilt=sum(p*tilt),bias_fair=sum(p*slope),bias_drawn=sum(p*(tilt+slope)))
})
emit(do.call(rbind,stats),"exact")
if(reps<2000) grid <- c(0,.175,.35)
out <- list();contr <- list()
for(s in seq_along(roots)) {
    set.seed(700000L+100L*i+s+if(reps<2000)10000L else 0L)
    loss <- run_batch(reps,arm,weights,inv,sat,C$G,roots[[s]],b,as.integer(v$N),nd,
                      pool[main],cdf[main],grid); err<-attr(loss,"bias")
    for(h in 1:2) for(g in seq_along(grid)) {
        M <- loss[,,g,h]; B <- err[,,g,h]; mse <- colMeans(M)
        out[[length(out)+1L]] <- data.frame(draw=i,field=names(roots)[s],denom=c("deposited","one_per_paired_assay")[h],
              strength=grid[g],design=main,pairs=reps,bias=colMeans(B),mcse_bias=apply(B,2,sd)/sqrt(reps),
              mse=mse,rmse=sqrt(mse),mcse_rmse=apply(M,2,sd)/sqrt(reps)/(2*sqrt(mse)))
        for(j in 1:3) {
            cluster <- setdiff(main,main[1:3]); x <- M[,j]-M[,match(cluster,main),drop=FALSE]
            contr[[length(contr)+1L]] <- data.frame(draw=i,field=names(roots)[s],denom=c("deposited","one_per_paired_assay")[h],
                  strength=grid[g],site=main[j],cluster=cluster,pairs=reps,mse_site_minus_cluster=colMeans(x),
                  mcse=apply(x,2,sd)/sqrt(reps))
        }
    }
}
emit(do.call(rbind,out),"direct");emit(do.call(rbind,contr),"contrasts")
