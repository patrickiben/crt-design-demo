#!/usr/bin/env Rscript
# The searched site design (local_search) on eight candidate sets, against the nine published cluster pools
# at c = 0.35: 400 batches of 200 per set and field. Claude (Opus 5.5), 5 December 2026; paths set for
# stronger_designs/candidate_spread/ on 7 December 2026, with the computation unchanged.
# Usage, from this folder: Rscript --vanilla replicate.R OUTDIR [WORKERS]   (run_all.zsh: OUTDIR = candidate_sets)
# The package root is found from this script's location, three folders up.
# Reads package scripts only; every write goes to OUTDIR. Reuses run.R's setup lines
# (preparation + direct.cpp engine), search.cpp, and stronger.R's calc/search logic.
args <- commandArgs(trailingOnly=TRUE)
outdir <- normalizePath(args[1], mustWork=TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
pkg <- normalizePath(file.path(dirname(normalizePath(script)), "../../.."))
workers <- if (length(args) >= 2) as.integer(args[2]) else 4L
stopifnot(workers <= 4L)
runs <- file.path(pkg, "reframe_runs")
t0 <- proc.time()[["elapsed"]]
say <- function(...) { cat(sprintf("[%6.1fs] ", proc.time()[["elapsed"]]-t0), sprintf(...), "\n", sep=""); flush.console() }

# --- setup copied by evaluation from run.R (lines 'pkg <-' up to '# Verify the C'), as stronger.R does
setwd(file.path(runs, "crossover_check"))
q <- readLines("run.R"); lo <- grep("^pkg <-", q); hi <- grep("^# Verify the C", q) - 1
stopifnot(length(lo)==1, length(hi)==1)
eval(parse(text=q[lo:hi]))
stopifnot(Sys.getenv("CCR_OUT") == tempdir())
setwd(file.path(runs, "stronger_designs"))
Rcpp::sourceCpp("search.cpp")
setwd(outdir)
say("setup done; %d designs in run.R pool list", length(pool))

# --- stronger.R lines 12-23 verbatim logic
dd <- log(.5); cc <- .35
site_weights <- function(a) { r <- qr.resid(qr(site_X),a); sweep(r,2,colSums(r*r),"/") }
calc <- function(a) {
  ex <- a*(C$G%*%(1-a))+(1-a)*(C$G%*%a)
  s <- 1-exp(-ex/C$kappa); w <- site_weights(a)
  coef <- colSums(w*(a+cc*s*(1-2*a)))*dd
  list(E=ex,s=s,w=w,bias=coef-dd,balance=apply(a,2,S$bal_score),mean_exposure=colMeans(s))
}
# stronger.R lines 26-42 for one seed: returns the local_search matrix and a summary row
build_local <- function(seed) {
  if (seed==20260610) a <- S$A else {
    set.seed(seed)
    a <- vapply(seq_len(S$POOL), function(.) S$rand_alloc(), integer(n))
  }
  f <- calc(a); raw_flux <- 2*colSums(a*(C$G%*%(1-a)))
  raw <- head(order(rank(f$balance)+rank(raw_flux)),40)
  if (seed==20260610) stopifnot(identical(raw,S$CRR_pool))
  optimized <- improve_allocations(a[,raw],C$G,S$covmat,as.integer(S$v$strat))
  z <- calc(optimized); z0 <- calc(a[,raw])
  stopifnot(all(z$mean_exposure<=z0$mean_exposure+1e-10), all(z$balance<=z0$balance+1e-10),
            all(rowsum(optimized,S$v$strat)==rowsum(a[,raw],S$v$strat)))
  list(a=optimized, z=z, row=data.frame(seed=seed, design="local_search", starts=ncol(optimized),
       distinct=nrow(unique(t(optimized))), mean_balance=mean(z$balance),
       mean_exposure=mean(z$mean_exposure), fair_noise_free_bias=mean(z$bias)))
}
clusters <- names(C$pools)
stopifnot(length(clusters)==9L)
# ---- Claude's replication block: fresh outcome seeds, 400 batches, strength 0.35 only ----
setTimeLimit(elapsed=1500)
seeds <- c(20260610,101,202,303,404,505,606,707)
locs <- lapply(seeds, build_local)
write.csv(do.call(rbind, lapply(locs, `[[`, "row")), file.path(outdir,"rep_build.csv"), row.names=FALSE)
pA <- pool[clusters]; cA <- cdf[clusters]
NB <- 400L
jobs <- expand.grid(batch=seq_len(NB), structure=1:3, cat=seq_along(seeds))
chunks <- split(seq_len(nrow(jobs)), rep(seq_len(24), each=NB))
allres <- list()
for (ci in seq_along(chunks)) {
  res <- parallel::mclapply(chunks[[ci]], function(i) {
    k <- jobs$cat[i]; s <- jobs$structure[i]; batch <- jobs$batch[i]
    L <- locs[[k]]
    assignment <- cbind(arm, L$a); W <- cbind(weights, L$z$w)
    iE <- cbind(invE, 1/L$z$E); sA <- cbind(sat, L$z$s)
    p <- pA; cd <- cA
    p[["local_search"]] <- ncol(arm) + seq_len(40); cd[["local_search"]] <- seq_len(40)/40
    seed <- 55000000L + 100000L*k + 1000L*s + batch
    set.seed(seed)
    x <- run_batch(200L, assignment, W, iE, sA, C$G, roots[[s]], b, n_orig, n_distinct, p, cd, .35)
    e <- attr(x,"bias")
    data.frame(catalogue=k, cand_seed=seeds[k], structure=structures[s], batch, seed,
               design=names(p), mse=as.vector(apply(x[,,1,2,drop=FALSE],2,mean)),
               bias=as.vector(apply(e[,,1,2,drop=FALSE],2,mean)))
  }, mc.cores=workers, mc.set.seed=FALSE)
  stopifnot(all(vapply(res, is.data.frame, TRUE)))
  allres[[ci]] <- do.call(rbind, res)
  say("chunk %d of 24 done (catalogue %d, structure %d)", ci, jobs$cat[chunks[[ci]][1]], jobs$structure[chunks[[ci]][1]])
}
out <- do.call(rbind, allres)
con <- gzfile(file.path(outdir,"rep_batches.csv.gz"),"wt"); write.csv(out,con,row.names=FALSE); close(con)
say("replication simulated: %d rows", nrow(out))
