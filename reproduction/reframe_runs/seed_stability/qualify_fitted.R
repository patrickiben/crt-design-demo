# Sourced after fitted.cpp has been loaded. Match independently simulated, refitted R trials.
qualify_cpp <- function() {
    # Include a site pool, the aggregate cluster pool and a selected cluster pool.
    selected <- c("SR","CRR","SR-cluster","FULL")
    set.seed(61297); est <- fitted_trials(3L,arm,sat,inv,C$G,b,as.integer(v$N),roots[[1]],pool[selected],cdf[selected],plans)
    ref <- array(0,dim(est))
    set.seed(61297)
    for(r in 1:3) {
        base <- b+drop(roots[[1]]%*%rnorm(n))
        for(d in seq_along(selected)) {
            nm <- selected[d];u <- runif(1);k <- pool[[nm]][which(u<=cdf[[nm]])[1]]
            a <- arm[,k];cross <- C$G*outer(a,a,"!=");ex <- rowSums(cross); sat_k <- 1-exp(-ex/C$kappa)
            for(cc in 1:4) {
                delta <- c(0,0,log(.5),log(.5))[cc];strength <- c(0,.35,0,.35)[cc]
                initial <- base+delta*a
                eta <- (1-strength*sat_k)*initial+strength*sat_k*drop(cross%*%initial)/ex
                y <- rbinom(n,as.integer(v$N),plogis(eta));el <- log((y+.5)/(v$N-y+.5))
                for(t in 1:3){
                    site <- k<=nsite;if(!site && t==3L)next
                    keep <- if(t==2L) sat_k<=quantile(sat_k,.7) else rep(TRUE,n)
                    id <- if(site) seq_len(n) else C$CL[,k-nsite]
                    av <- function(x) as.numeric(tapply(x[keep],id[keep],mean))
                    dd <- data.frame(y=av(el),a=av(a),b=av(b),st=factor(av(v$strat)),s=av(sat_k),d=av(sat_k*(drop(cross%*%b)/ex-b)))
                    if(!site && (sum(dd$a==1)<2||sum(dd$a==0)<2))next
                    both <- all(tapply(dd$a,dd$st,function(z)length(unique(z))==2))
                    ff <- lm(reformulate(c("a",if(nlevels(dd$st)>1 && (site||both))"st","b",if(t==3L)c("s","a:s","d")),response="y"),dd)
                    if(df.residual(ff)<1||!is.finite(coef(ff)[["a"]]))next
                    beta <- coef(ff)[["a"]];ci<-confint(ff,"a");e <- beta-delta
                    ref[,t,cc,d] <- ref[,t,cc,d]+c(1,e,e^2,e^4,ci[1]<=delta&&ci[2]>=delta,ci[1]>0||ci[2]<0)
                }
            }
        }
    }
    maxerr <- max(abs(as.numeric(ref)-as.numeric(est)));cat("R/C++ event, fit and moment comparison: maximum absolute difference",maxerr,"\n")
    stopifnot(maxerr<1e-8)
}
qualify_cpp()
