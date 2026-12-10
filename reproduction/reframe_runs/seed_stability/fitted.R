#!/usr/bin/env Rscript
# As-drawn design orientations and deposited survey denominators, as in main tables.
args <- commandArgs(TRUE); i <- as.integer(args[1]);reps <- as.integer(args[2])
confirm <- length(args)>=3L && args[3]=="confirm"
stopifnot(i %in% 0:8,reps>=2L, !confirm || i %in% c(6L,8L))
source("inputs.R"); I <- get_inputs(i);invisible(list2env(I,environment()))
make_plan <- function(k,analysis,keep=NULL) {
    a <- arm[,k]; site <- k<=nsite
    if(analysis==3L&&!site) return(NULL)
    if(is.null(keep))keep <- if(analysis==2L) sat[,k]<=quantile(sat[,k],.7) else rep(TRUE,n)
    id <- if(site) seq_len(n) else C$CL[,k-nsite]
    p <- as.integer(factor(id[keep]))
    g <- rep(-1L,n);g[keep] <- p-1L
    mult <- numeric(n);mult[keep] <- 1/tabulate(p)[p]
    agg <- function(z) as.numeric(rowsum(z[keep]*mult[keep],p,reorder=TRUE))
    aa <- round(agg(a)); st <- factor(round(agg(v$strat)));base <- agg(b)
    if(!site && (sum(aa>.5)<2L || sum(aa<.5)<2L))return(NULL)
    X <- cbind(one=1,arm=aa)
    if(nlevels(st)>1 && (site||all(tapply(aa,st,function(z)length(unique(z))==2L))))X <- cbind(X,stratum=as.integer(st))
    X <- cbind(X,baseline=base)
    if(analysis==3L) X <- cbind(X,sat=agg(sat[,k]),disp=agg(disp[,k]),interaction=aa*agg(sat[,k]))
    q <- qr(X); if(length(aa)<=q$rank)return(NULL)
    w <- as.numeric(qr.coef(q,diag(length(aa)))[2L,]);if(anyNA(w))return(NULL)
    list(group=g,mult=mult,weight=w,Q=unname(qr.Q(q)[,seq_len(q$rank),drop=FALSE]),
         threshold=qt(.975,length(aa)-q$rank),norm=sqrt(sum(w^2)))
}
plans <- lapply(seq_len(ncol(arm)),function(k) lapply(1:3,function(j)make_plan(k,j)))
# Compare fitted contrasts, interval widths and two-sided p<.05 against ordinary lm()
# at several allocations per pool, including thresholded clusters and the site interaction.
set.seed(5911+i); yy <- rbinom(n,as.integer(v$N),v$p0); z <- log((yy+.5)/(v$N-yy+.5))
qual <- c(estimate=0,halfwidth=0);checked <- 0L
for(k in unique(unlist(lapply(pool,function(ix) head(ix,4L))))) for(aidx in 1:3) {
    if(aidx==3L && k>nsite) next
    keep <- if(aidx==2L) sat[,k]<=quantile(sat[,k],.7) else rep(TRUE,n)
    a <- arm[,k]; id <- if(k<=nsite) seq_len(n) else C$CL[,k-nsite]
    groupmean <- function(x) as.numeric(tapply(x[keep],id[keep],mean))
    d <- data.frame(y=groupmean(z),arm=groupmean(a),p0=groupmean(b),
                    strat=factor(round(groupmean(v$strat))),s=groupmean(sat[,k]),ds=groupmean(disp[,k]))
    both <- all(tapply(d$arm,d$strat,function(x)length(unique(x))==2L))
    terms <-c("arm",if(nlevels(d$strat)>1&&(k<=nsite||both))"strat","p0",if(aidx==3L)c("s","arm:s","ds"))
    plan <- plans[[k]][[aidx]]
    if(k>nsite && (sum(d$arm==1)<2||sum(d$arm==0)<2)){stopifnot(is.null(plan));next}
    fit <- lm(reformulate(terms,response="y"),d)
    if(!is.finite(coef(fit)["arm"])||df.residual(fit)<1){stopifnot(is.null(plan));next}
    b0 <- sum(plan$weight*d$y);rss <- sum(d$y^2)-sum(crossprod(plan$Q,d$y)^2)
    hw <- plan$threshold*plan$norm*sqrt(max(0,rss)/df.residual(fit))
    qual <- pmax(qual,c(abs(b0-coef(fit)[["arm"]]),abs(hw-confint(fit,"arm")[2]+coef(fit)[["arm"]])))
    checked <- checked+1L
}
print(c(fits=checked,qual));stopifnot(checked>=75L,max(qual)<1e-8)
Rcpp::sourceCpp("fitted.cpp")
source("qualify_fitted.R",local=TRUE)
if(confirm) pool <- pool[if(i==8L)"CRR" else c("CR-cluster","TRIM")]
if(reps<1000L) pool <- pool[seq_len(min(12L,length(pool)))]
out <- list()
for (ss in seq_along(roots)) {
    set.seed(800000+i*100+ss+if(confirm)20000L else if(reps<1000L)10000L else 0L)
    X <- fitted_trials(reps,arm,sat,inv,C$G,b,as.integer(v$N),roots[[ss]],pool,cdf[names(pool)],plans)
    for(d in seq_along(pool))for(m in 1:3)for(c in 1:4) {
        x <- X[,m,c,d];N <- x[1]; if(N<2)next
        bias<-x[2]/N;mse<-x[3]/N;rmse<-sqrt(mse);cov<-x[5]/N;reject<-x[6]/N
        out[[length(out)+1L]] <- data.frame(draw=i,field=names(roots)[ss],design=names(pool)[d],
             analysis=c("ordinary","excluded","exposure_adjusted")[m],delta=c(0,0,log(.5),log(.5))[c],
             strength=c(0,.35,0,.35)[c],attempted=reps,n=N,bias=bias,mcse_bias=sqrt(max(0,mse-bias^2)/(N-1)),
             rmse=rmse,mcse_rmse=sqrt(max(0,x[4]/N-mse^2)/(N-1))/(2*rmse),
             coverage_n=x[5],coverage=cov,mcse_coverage=sqrt(cov*(1-cov)/N),
             rejection_n=x[6],rejection=reject,mcse_rejection=sqrt(reject*(1-reject)/N))
    }
}
dir.create("results",showWarnings=FALSE)
write.csv(do.call(rbind,out),sprintf("results/%s_%02d_fitted.csv",if(confirm)"confirm" else if(reps<1000L)"pilot" else "seed",i),row.names=FALSE)
