# Used from reframe_runs/seed_stability. Original archived geography and design rules.
get_inputs <- function(i) {
    pkg <- normalizePath("../..")
    work <- tempfile("seed_design"); dir.create(work)
    on.exit(unlink(work,recursive=TRUE))
    Sys.setenv(CCR_CACHE=work,CCR_OUT=work,CCR_VARSTRUCT="site",CCR_RANGE_KM="10",
               VECLIB_MAXIMUM_THREADS="1")
    stopifnot(file.copy(file.path(pkg,"cache","map_pr_uganda.rds"),work))
    if (i==0L) {
        for (f in c("ds_results.rds","ds_foundation.rds")) stopifnot(file.copy(file.path(pkg,"cache",f),work))
    } else {
        obj <- readRDS(sprintf("catalogues/seed_%02d.rds",i))
        saveRDS(obj$foundation,file.path(work,"ds_foundation.rds"))
        saveRDS(obj$full,file.path(work,"ds_results.rds"))
    }
    setup <- function(file,end,seed=NULL) {
        z <- readLines(file)
        z <- z[seq_len(which(startsWith(z,end))[1]-1L)]
        if (!is.null(seed)) {
            at <- which(startsWith(z,"set.seed("));stopifnot(length(at)==1L)
            z[at] <- sprintf("set.seed(%dL)",seed)
        }
        e <- new.env(parent=globalenv());eval(parse(text=z),e);e
    }
    S <- setup("../step2/icc_site_step2.R","logit <- function",if(i>0L)610000L+i)
    C <- setup("../step4/icc_objectives_step4.R","simulate_outcomes <- function",if(i>0L)630000L+i)
    v <- C$v; b <- qlogis(v$p0); n <- nrow(v); nsite <- ncol(S$A)
    stopifnot(n==57L,all(v$N==S$v$N),max(abs(v$p0-S$v$p0))<1e-12,max(abs(S$G-C$G))<1e-8)
    arm <- unname(cbind(S$A,C$A_ds)); storage.mode(arm) <- "double"
    cross <- arm*(C$G%*%(1-arm))+(1-arm)*(C$G%*%arm)
    inv <- 1/cross;sat <- 1-exp(-cross/C$kappa)
    disp <- sat*((arm*(C$G%*%((1-arm)*b))+(1-arm)*(C$G%*%(arm*b)))*inv-b)
    weights <- matrix(0,n,ncol(arm))
    r <- qr.resid(qr(model.matrix(~factor(v$strat)+b)),S$A)
    weights[,seq_len(nsite)] <- sweep(r,2,colSums(r^2),"/")
    for(j in seq_len(ncol(C$A_ds))) {
        id <- C$CL[,j];a <- C$A_ds[,j]; av <- function(z) as.numeric(tapply(z,id,mean))
        r <- qr.resid(qr(model.matrix(~factor(av(v$strat))+av(b))),av(a))
        weights[,nsite+j] <- (r/sum(r^2)/tabulate(id))[id]
    }
    stopifnot(max(abs(colSums(weights)))<1e-11,max(abs(colSums(weights*arm)-1))<1e-11)
    pool <- c(list(SR=S$SR_pool,CR=S$CR_pool,CRR=S$CRR_pool),
              lapply(C$pools,function(x) nsite+x),
              lapply(split(seq_len(ncol(C$A_ds)),C$part),function(x) nsite+x))
    cdf <- lapply(pool,function(x) seq_along(x)/length(x))
    p <- C$part[C$pools[["SR-FULLmix"]]]
    cdf[["SR-FULLmix"]] <- cumsum(as.numeric(C$mix[p])/sum(C$mix)/as.numeric(table(p)[p]))
    for(j in which(lengths(cdf)>0)) cdf[[j]][length(cdf[[j]])] <- 1
    retained <- lengths(pool)>0
    pool <- pool[retained]; cdf <- cdf[retained]
    nd <- as.integer(v$N); ii <- c(8,33,50);nd[ii] <- nd[ii]/2L
    stopifnot(sum(nd)==10281)
    sigma <- sqrt(.05/.95*pi^2/3)
    roots <- lapply(list(independent=diag(n),shared10=.5*(diag(n)+exp(-C$D/10)),
                         shared50=.5*(diag(n)+exp(-C$D/50))),function(z)sigma*t(chol(z)))
    list(C=C,S=S,v=v,n=n,b=b,nsite=nsite,arm=arm,weights=weights,inv=inv,sat=sat,
         disp=disp,pool=pool,cdf=cdf,nd=nd,roots=roots)
}
