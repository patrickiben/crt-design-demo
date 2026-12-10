#!/usr/bin/env Rscript
# Additional short endpoint runs for small within-unit and resolution contrasts.
args <- commandArgs(TRUE); draw <- as.integer(args[1]);nrep <- as.integer(args[2])
stopifnot(draw %in% 0:8,nrep>=2000)
source("inputs.R"); I <- get_inputs(draw);invisible(list2env(I,environment()))
Rcpp::sourceCpp("../crossover_check/direct.cpp")
pairs <- rbind(c("FULL","SR-FULLmix"),c("FULL","SR-K8"),c("SR","CR"),c("SR","CRR"),
               c("SR-cluster","SR-K8"),c("FULL","CC-cluster"))
parts8 <- grep(" 8$",names(pool),value=TRUE)
finer <- grep(" (12|16)$",names(pool),value=TRUE)
pairs <- rbind(pairs,as.matrix(expand.grid(finer,parts8,stringsAsFactors=FALSE)))
main <- unique(as.vector(pairs));result <- list()
for(s in seq_along(roots)) {
    set.seed(910000L+draw*100L+s)
    m <- run_batch(nrep,arm,weights,inv,sat,C$G,roots[[s]],b,as.integer(v$N),nd,pool[main],cdf[main],.35)
    e <- attr(m,"bias")
    for(j in seq_len(nrow(pairs)))for(h in 1:2) {
        a <- match(pairs[j,1],main);bidx <- match(pairs[j,2],main); diff <- e[,a,1,h]-e[,bidx,1,h]
        result[[length(result)+1]]<-data.frame(draw=draw,field=names(roots)[s],denom=c("deposited","one_per_paired_assay")[h],
                first=pairs[j,1],second=pairs[j,2],pairs=nrep,delta_bias=mean(diff),mcse=sd(diff)/sqrt(nrep))
    }
}
write.csv(do.call(rbind,result),sprintf("results/seed_%02d_within_contrasts.csv",draw),row.names=FALSE)
