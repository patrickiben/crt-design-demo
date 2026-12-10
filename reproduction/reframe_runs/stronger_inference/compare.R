# Known-range site GLS on the published 40-assignment balance-and-low-exposure pool.
# Run from any directory: Rscript reframe_runs/stronger_inference/compare.R benchmark|production
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L, args %in% c("benchmark","production"))
mode <- args[[1]]
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here,"../.."))
Sys.setenv(CCR_CACHE=file.path(root,"cache"), CCR_OUT=tempdir(), CCR_VARSTRUCT="spatial", CCR_RANGE_KM="10")
src <- readLines(file.path(root,"reframe_runs/step2/icc_site_step2.R"))
S <- new.env(parent=globalenv())
eval(parse(text=src[seq_len(grep("^cell <- function",src)[1]-1L)]),S)
n <- S$n; sizes <- S$v$N; b <- qlogis(S$v$p0)
sigma <- sqrt(.05/.95*pi^2/3)
pool <- S$CRR_pool
stopifnot(n==57, length(pool)==40, sum(sizes)==13797)
spectra <- list("10"=.5*sigma^2*(diag(n)+exp(-S$D/10)+diag(1e-10,n)),
                "50"=.5*sigma^2*(diag(n)+exp(-S$D/50)+diag(1e-10,n)))
# Fixed null working variances: latent spatial logit covariance plus first-order baseline
# binomial empirical-logit noise. All methods fit the same mean terms on the same trial.
diag_binom <- 1/(sizes*S$v$p0*(1-S$v$p0))
config <- function(a) {
    cross <- S$G * outer(a,a,"!="); total <- rowSums(cross)
    B <- sweep(cross,1,total,"/")
    s <- 1-exp(-total/S$kappa); ds <- s*(drop(B%*%b)-b)
    X <- cbind(intercept=1, arm=a, stratum=as.integer(S$v$strat==2), baseline=b)
    list(a=a, B=B, s=s, ds=ds, X=list(ordinary=X,exposure_adjusted=cbind(X,s=s,arm_s=a*s,dspill=ds)))
}
configs <- lapply(pool,function(i)config(S$A[,i]))
working <- function(Vshape) {
    L <- t(chol(Vshape))
    forwardsolve(L,diag(n))
}
fit <- function(X,Y,W) {
    Xw <- W%*%X
    Yw <- W%*%Y
    q <- qr(Xw)
    stopifnot(q$rank==ncol(Xw))
    e <- unname(qr.coef(q,Yw)[2,,drop=FALSE]); rss <- colSums(qr.resid(q,Yw)^2)
    df <- n-ncol(Xw); v <- chol2inv(chol(crossprod(Xw)))[2,2]
    list(est=drop(e),se=sqrt(rss/df*v),crit=qt(.975,df))
}
test_numeric <- function(V) {
    set.seed(21801); d <- configs[[1]]
    z <- S$simulate_outcomes(d$a,0,0,sigma)
    stopifnot(max(abs(z$s-d$s))<1e-12, max(abs(z$dspill-d$ds))<1e-12)
    emp <- log((z$y+.5)/(sizes-z$y+.5))
    gaps <- c()
    for (type in names(d$X)) {
        X <- d$X[[type]]
        for (shape in list(diag(n),diag(diag(V)),V)) {
            W <- working(shape); got <- fit(X,matrix(emp,n,1),W)
            ref <- summary(lm(drop(W%*%emp)~I(W%*%X)-1))$coefficients[2,1:2]
            gaps <- c(gaps,abs(got$est-ref[1]),abs(got$se-ref[2]))
        }
        plain <- S$estimate2(z$y,d$a,expo=if(type=="ordinary") NULL else list(s=d$s,dspill=d$ds))
        dr <- fit(X,matrix(emp,n,1),diag(n))
        gaps <- c(gaps,abs(dr$est-plain[12]),abs((dr$est-dr$crit*dr$se)-plain[13]))
    }
    stopifnot(max(gaps)<1e-8)
    max(gaps)
}
evaluate <- function(range,delta,cstrength,reps,seed) {
    set.seed(seed)
    nby <- tabulate(sample.int(length(pool),reps,replace=TRUE),nbins=length(pool))
    Vu <- spectra[[range]]
    V <- Vu + diag(diag_binom)
    Wlist <- list(OLS=diag(n),diagonal_GLS=working(diag(diag(V))),spatial_GLS=working(V))
    ans <- list()
    for (j in which(nby>0)) {
        d <- configs[[j]]; m <- nby[j]
        innov <- matrix(rnorm(n*m),n,m)
        eta0 <- b + delta*d$a + t(chol(Vu))%*%innov
        eta <- (1-cstrength*d$s)*eta0 + cstrength*d$s*(d$B%*%eta0)
        y <- matrix(rbinom(n*m,rep(sizes,m),plogis(eta)),n,m)
        el <- log((y+.5)/(sizes-y+.5))
        # Stronger oracle sensitivity: propagate the stipulated contamination blend on the
        # latent field and baseline. No alternative treatment effect enters the weights.
        weights <- Wlist
        if (cstrength==0) {
            weights$blend_spatial_GLS <- Wlist$spatial_GLS
        } else {
            H <- diag(1-cstrength*d$s) + cstrength*d$s*d$B
            pnull <- plogis(H%*%b)
            Vblend <- H%*%Vu%*%t(H) + diag(drop(1/(sizes*pnull*(1-pnull))))
            weights$blend_spatial_GLS <- working(Vblend)
        }
        for (type in names(d$X)) {
            fits <- lapply(weights,function(W)fit(d$X[[type]],el,W))
            ordinary <- fits$OLS
            for (method in names(fits)) {
                z <- fits[[method]]; e <- z$est-delta
                reject <- abs(z$est)>z$crit*z$se; base_reject <- abs(ordinary$est)>ordinary$crit*ordinary$se
                cover <- abs(e)<=z$crit*z$se
                base_cover <- abs(ordinary$est-delta)<=ordinary$crit*ordinary$se
                ans[[length(ans)+1L]] <- data.frame(type=type,method=method,n=m,err=sum(e),e2=sum(e^2),
                    e4=sum(e^4),se=sum(z$se),covered=sum(cover),rejected=sum(reject),
                    reject_gained=sum(reject & !base_reject),reject_lost=sum(!reject & base_reject),
                    cover_gained=sum(cover & !base_cover),cover_lost=sum(!cover & base_cover))
            }
        }
    }
    a <- do.call(rbind,ans); a <- aggregate(a[setdiff(names(a),c("type","method"))],a[c("type","method")],sum)
    a$bias <- a$err/a$n; a$rmse <- sqrt(a$e2/a$n)
    a$mcse_bias <- sqrt((a$e2-a$err^2/a$n)/(a$n-1)/a$n)
    a$mcse_rmse <- sqrt((a$e4-a$e2^2/a$n)/(a$n-1)/a$n)/(2*a$rmse)
    a$mean_se <- a$se/a$n
    a$rejection <- a$rejected/a$n; a$coverage <- a$covered/a$n
    a$mcse_rejection <- sqrt(a$rejection*(1-a$rejection)/a$n)
    for (m in c("reject","cover")) {
        inc <- a[[paste0(m,"_gained")]]; dec <- a[[paste0(m,"_lost")]]; d <- (inc-dec)/a$n
        a[[paste0(m,"_difference")]] <- d
        a[[paste0(m,"_difference_mcse")]] <- sqrt(((inc+dec)-a$n*d^2)/(a$n-1)/a$n)
    }
    cbind(range_km=as.numeric(range),delta=delta,c=cstrength,seed=seed,design="balance_low_exposure",a)
}
# Check the vectorized contamination law against native binomial output, using
# exactly the native two-normal simulation stream here so all counts can be compared.
for (rr in names(spectra)) {
    S$CHOL <- t(chol(exp(-S$D/as.numeric(rr))+diag(1e-10,n)))
    native_cov <- sigma^2/2*(tcrossprod(S$CHOL)+diag(n))
    stopifnot(max(abs(native_cov-spectra[[rr]]))<1e-13)
    for (idx in c(1L,20L,40L)) for (cc in c(0,.35)) for (delta in c(0,log(.5))) {
        d <- configs[[idx]]
        set.seed(7510+idx); native <- S$simulate_outcomes(d$a,delta,cc,sigma)
        set.seed(7510+idx); field <- S$spatial_u(sigma)
        eta0 <- b+field+delta*d$a
        HH <- diag(1-cc*d$s)+cc*d$s*d$B
        generated <- rbinom(n,sizes,plogis(HH%*%eta0))
        stopifnot(identical(native$y,generated),max(abs(native$s-d$s))<1e-12,
                  max(abs(native$dspill-d$ds))<1e-12)
    }
}
S$CHOL <- t(chol(exp(-S$D/10)+diag(1e-10,n)))
gap <- test_numeric(spectra[['10']]+diag(diag_binom))
nrep <- if(mode=="benchmark") 1000L else 20000L
g <- if(mode=="benchmark") data.frame(range="10",delta=0,c=0) else
    expand.grid(range=c("10","50"),delta=c(0,log(.5)),c=c(0,.35),stringsAsFactors=FALSE)
timing <- system.time({
  res <- do.call(rbind,lapply(seq_len(nrow(g)),function(i) evaluate(as.character(g$range[i]),g$delta[i],g$c[i],nrep,320100L+i+if(mode=="production") 500L else 0L)))
})
out <- Sys.getenv("INFERENCE_OUT",here)
write.csv(res,file.path(out,paste0(mode,".csv")),row.names=FALSE)
cat("mode",mode,"n per DGM",nrep,"cells",nrow(g),"native and transformed fit max delta",format(gap,digits=12),"simulation elapsed",unname(timing['elapsed']),"seconds\n")
