#!/usr/bin/env Rscript
# Run from crossover_check/, the folder above this one, as run.R is run there:
#   Rscript --vanilla with_balance_only/run_with_CR.R production 200 100 3
# Variant of crossover_check/run.R (Claude (Opus 5.5), 7 December 2026): the balance-only site pool (CR) is added
# after the nine cluster pools, and the batches go to with_balance_only/<mode>_batches_with_CR.csv. Otherwise
# unchanged, seeds included; adding a design changes the random draws of every design.
# Production: Rscript --vanilla with_balance_only/run_with_CR.R production <pairs per batch> <batches per structure> <workers>
argv <- commandArgs(trailingOnly=TRUE)
mode <- match.arg(argv[1], c("benchmark", "production", "validation"))
get_arg <- function(i, default) if (length(argv)>=i) as.integer(argv[i]) else default
batch_size <- get_arg(2, if (mode=="production") 125L else 16L)
batches <- get_arg(3, if (mode=="production") 48L else 4L)
workers <- get_arg(4, if (mode=="production") 8L else 3L)
stopifnot(batch_size>=1, batches>=2, workers>=1)
grid <- seq(0, .4, by=.025)
pkg <- normalizePath("../..")
Sys.setenv(CCR_CACHE=file.path(pkg, "cache"), CCR_OUT=tempdir(),
           CCR_VARSTRUCT="site", CCR_RANGE_KM="10", VECLIB_MAXIMUM_THREADS="1")
Rcpp::sourceCpp("direct.cpp", verbose=FALSE)
setup <- function(file, anchor) {
    x <- readLines(file)
    stopat <- grep(anchor, x, fixed=TRUE)[1]
    stopifnot(is.finite(stopat))
    env <- new.env(parent=globalenv())
    eval(parse(text=x[seq_len(stopat-1)]), env)
    env
}
S <- setup("../step2/icc_site_step2.R", "logit <- function")
C <- setup("../step4/icc_objectives_step4.R", "simulate_outcomes <- function")
v <- C$v; n <- nrow(v); b <- qlogis(v$p0)
stopifnot(n==57, identical(v$N, as.numeric(S$v$N)) || all(v$N==S$v$N),
          max(abs(C$G-S$G))<1e-8, max(abs(C$v$p0-S$v$p0))<1e-12,
          max(abs(C$v$lat-S$v$lat))+max(abs(C$v$lon-S$v$lon))==0,
          identical(as.integer(factor(v$strat)), as.integer(factor(S$v$strat))))
arm <- unname(cbind(S$A, C$A_ds)); storage.mode(arm) <- "double"
E <- arm*(C$G %*% (1-arm))+(1-arm)*(C$G %*% arm)
stopifnot(all(E>0))
invE <- 1/E
sat <- 1-exp(-E/C$kappa)
weights <- matrix(0,n,ncol(arm))
site_X <- model.matrix(~factor(v$strat)+b)
site_res <- qr.resid(qr(site_X), S$A)
weights[,seq_len(ncol(S$A))] <- sweep(site_res,2,colSums(site_res^2),"/")
for (j in seq_len(ncol(C$A_ds))) {
    id <- C$CL[,j]; a <- C$A_ds[,j]
    cl_arm <- as.vector(tapply(a,id,mean))
    cl_base <- as.vector(tapply(b,id,mean))
    cl_strat <- factor(tapply(v$strat,id,mean))
    r <- qr.resid(qr(model.matrix(~cl_strat+cl_base)),cl_arm)
    weights[,ncol(S$A)+j] <- (r/sum(r^2)/tabulate(id))[id]
}
stopifnot(max(abs(colSums(weights)))<1e-12,max(abs(colSums(weights*arm)-1))<1e-12,
          max(abs(drop(crossprod(b,weights))))<1e-11)
pool <- c(list(SR=S$SR_pool, CRR=S$CRR_pool),
          lapply(C$pools, function(j) ncol(S$A)+j), list(CR=S$CR_pool))
cdf <- lapply(pool,function(j) seq_along(j)/length(j))
j <- C$pools[["SR-FULLmix"]]; p <- C$part[j]
w <- as.numeric(C$mix[p])/sum(C$mix)/as.numeric(table(p)[p])
stopifnot(abs(sum(w)-1)<1e-12)
cdf[["SR-FULLmix"]] <- cumsum(w)
for(j in seq_along(cdf)) cdf[[j]][length(cdf[[j]])] <- 1
n_orig <- as.integer(v$N); n_distinct <- n_orig
dup_sites <- match(c(2154L,2078L,2800L),n_orig)
stopifnot(identical(dup_sites,c(8L,50L,33L)),sum(n_orig%in%c(2154,2078,2800))==3L)
n_distinct[dup_sites] <- n_orig[dup_sites]/2
stopifnot(sum(n_orig)==13797,sum(n_distinct)==10281)
sigma <- sqrt(.05/.95*pi^2/3)
structures <- c("independent","shared10","shared50")
covariances <- setNames(list(diag(n),.5*(diag(n)+exp(-C$D/10)),.5*(diag(n)+exp(-C$D/50))),structures)
roots <- lapply(covariances,function(z) sigma*t(chol(z)))
for (nm in structures) stopifnot(max(abs(tcrossprod(roots[[nm]])/sigma^2-covariances[[nm]]))<1e-12)

# Verify the C++ blend and arm coefficients against direct reference algebra/lm, in both orientations.
set.seed(21057)
refs <- c(S$SR_pool[c(12,672,5718)],S$CRR_pool[1:3],
          ncol(S$A)+vapply(C$pools, function(pool) sample(pool,1), 1L))
max_eta <- 0; max_beta <- 0
for (ix in refs) for (flip in 0:1) for (nm in structures) {
    a <- if (flip==0) arm[,ix] else 1-arm[,ix]
    base <- b+drop(roots[[nm]]%*%rnorm(n))
    initial <- base+log(.5)*a
    cross <- C$G*outer(a,a,"!="); ex <- rowSums(cross)
    cc <- .225
    expected_eta <- initial*(1-cc*sat[,ix])+cc*sat[,ix]*drop(cross%*%initial)/ex
    eta <- check_eta(a,C$G,base,invE[,ix],sat[,ix],log(.5),cc)
    max_eta <- max(max_eta,abs(eta-expected_eta))
    for(N in list(n_orig,n_distinct)) {
        y <- rbinom(n,N,plogis(eta))
        el <- log((y+.5)/(N-y+.5))
        if (ix<=ncol(S$A)) {
            ref <- coef(lm(el~a+factor(v$strat)+b))[["a"]]
        } else {
            id <- C$CL[,ix-ncol(S$A)]
            df <- data.frame(el=tapply(el,id,mean),a=tapply(a,id,mean),
                             strat=factor(tapply(v$strat,id,mean)),b=tapply(b,id,mean))
            ref <- coef(lm(el~a+strat+b,data=df))[["a"]]
        }
        est <- (1-2*flip)*sum(weights[,ix]*el)
        max_beta <- max(max_beta,abs(ref-est))
    }
}
cat(sprintf("Reference qualification. Maximum eta error %.3g. Maximum coefficient error %.3g. Counts %d / %d.\n",
            max_eta,max_beta,sum(n_orig),sum(n_distinct)))
stopifnot(max_eta<1e-11,max_beta<1e-11)
if (mode=="validation") quit(save="no")

# The paired original and reversed orientations are averaged within each independent
# draw; the two denominator settings share the distinct-child binomial draw.
# The fields, allocation and both orientations are shared across c; fields are
# shared across designs within a draw. Match differences before computing MCSE.
design <- names(pool)
one_batch <- function(task) {
    str_id <- task[[1]]; batch_id <- task[[2]]
    seed <- 400000L + str_id*10000L + batch_id + if (mode=="benchmark") 50000L else 0L
    set.seed(seed)
    m <- run_batch(batch_size,arm,weights,invE,sat,C$G,roots[[str_id]],b,
                   n_orig,n_distinct,pool,cdf,grid)
    bias <- attr(m,"bias")
    cell <- as.data.frame.table(apply(m,2:4,mean),responseName="mse",stringsAsFactors=FALSE)
    cell$bias <- as.vector(apply(bias,2:4,mean))
    names(cell)[1:3] <- c("design","strength","denom")
    cell$design <- rep(design, length(grid)*2)
    cell$strength <- rep(rep(grid,each=length(design)),2)
    cell$denom <- rep(c("original","distinct_children"),each=length(grid)*length(design))
    cell$structure <- structures[str_id];cell$batch <- batch_id; cell$seed <- seed
    cell
}
tasks <- expand.grid(s=seq_along(structures),batch=seq_len(batches))
start <- proc.time()
out <- parallel::mclapply(seq_len(nrow(tasks)),function(i) one_batch(as.list(tasks[i,])),
                          mc.cores=workers,mc.set.seed=FALSE)
stopifnot(all(vapply(out,is.data.frame,TRUE)))
result <- do.call(rbind,out)
elapsed <- proc.time()-start
write.csv(result,file.path("with_balance_only",paste0(mode,"_batches_with_CR.csv")),row.names=FALSE)
cat(sprintf("%s: %d independent orientation pairs per batch; %d batches per structure; %d workers; %d grid points; %d designs; %d structures.\n", mode,batch_size,batches,workers,length(grid),length(pool),length(structures)))
print(elapsed)
cat("R version:",R.version.string," Rcpp:",as.character(packageVersion("Rcpp")),"\n")
