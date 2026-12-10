#!/usr/bin/env Rscript
# Run here. Fixed inverse-square-design catalogues, varying *generating* kernel.
own <- normalizePath("."); setwd("../seed_stability")
source("inputs.R"); I <- get_inputs(0L); invisible(list2env(I,environment()))
setwd(own)
Rcpp::sourceCpp("../stronger_designs/search.cpp")
optimized <- improve_allocations(S$A[,S$CRR_pool],C$G,S$covmat,as.integer(S$v$strat))
r <- qr.resid(qr(model.matrix(~factor(v$strat)+b)),optimized)
W <- cbind(weights,sweep(r,2,colSums(r^2),"/"));A <- cbind(arm,optimized)
pool <- pool[seq_len(12L)];cdf <- cdf[names(pool)]
pool$local_search <- ncol(arm)+seq_len(ncol(optimized));cdf$local_search <- seq_len(40)/40
stopifnot(max(abs(colSums(W)))<1e-11,max(abs(colSums(W*A)-1))<1e-11)
refcode <- readLines("../../supporting/PROPOSED_sensitivity_MAP.R")
lo <- which(startsWith(refcode,"Dexp <-")); hi <- which(startsWith(refcode,"kappas <-"))
stopifnot(length(lo)==1,length(hi)==1)
D <- C$D;Dfloor <- C$Dfloor;G <- C$G
eval(parse(text=refcode[lo:hi]))
delta <- log(.5);strength <- .35;res <- list();err <- 0
for(kn in names(kernels)) {
    g <- kernels[[kn]]; ex <- A*(g%*%(1-A))+(1-A)*(g%*%A)
    sat <- 1-exp(-ex/kappas[[kn]]); bf <- strength*delta*colSums(W*sat*(1-2*A))
    for(nm in names(pool)) {
        idx <- pool[[nm]]; prob <- diff(c(0,cdf[[nm]]))
        # Independently form each oriented, blended potential-outcome vector for three
        # fixed allocations per design. Refit native lm, including averaging in clusters.
        for(k in unique(idx[c(1L,ceiling(length(idx)/2),length(idx))])) {
            a <- A[,k]
            if(k>nsite && k<=ncol(arm)) id <- C$CL[,k-nsite] else id <- seq_len(n)
            av <- function(x) as.numeric(tapply(x,id,mean))
            es <- sapply(list(a,1-a),function(label){
                g_cross <- g*outer(label,label,"!="); e <- rowSums(g_cross)
                saturation <- 1-exp(-e/kappas[[kn]])
                init <- b+delta*label; avcross <- ifelse(e>0,drop(g_cross%*%init)/e,init)
                eta <- (1-strength*saturation)*init+strength*saturation*avcross
                df <- data.frame(el=av(eta),arm=av(label),base=av(b),strat=factor(av(v$strat)))
                coef(lm(el~arm+base+strat,df))[["arm"]]-delta
            })
            err <- max(err,abs(mean(es)-bf[k]))
        }
        res[[length(res)+1L]] <- data.frame(kernel=kn,design=nm,n_allocations=length(idx),
                 fair_latent_bias=sum(prob*bf[idx]),mean_saturated_exposure=sum(prob*colMeans(sat[,idx,drop=FALSE])))
    }
}
out <- do.call(rbind,res);stopifnot(nrow(out)==52L,err<1e-12)
baseline <- read.csv("../seed_stability/results/seed_00_exact.csv")
x <- merge(subset(out,kernel=="gravity d^-2 (as designed)"),baseline,by="design")
prior <- read.csv("../stronger_designs/candidate_search.csv")
before <- subset(prior,seed==20260610&design=="local_search")$fair_noise_free_bias
stopifnot(nrow(x)==12L,max(abs(x$fair_latent_bias-x$bias_fair))<1e-12,
          length(before)==1L,abs(before-subset(out,design=="local_search"&kernel=="gravity d^-2 (as designed)")$fair_latent_bias)<1e-12)
write.csv(out,"latent_bias.csv",row.names=FALSE)
cat("52 combinations; three allocations per pool/kernel independently refitted in both orientations; maximum coefficient discrepancy",err,"\n")
print(reshape(out[,c("design","kernel","fair_latent_bias")],idvar="design",timevar="kernel",direction="wide"),row.names=FALSE,digits=4)
