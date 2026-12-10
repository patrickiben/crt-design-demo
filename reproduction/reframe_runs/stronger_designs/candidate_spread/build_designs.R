#!/usr/bin/env Rscript
# Claude (Opus 5.5), 7 December 2026.
# Builds the searched site design ("local_search") on
#   A. the eight candidate sets with the cluster pools as published (candidate seeds 20260610, 101, 202, ..., 707),
#      by the logic of stronger.R lines 26-42, as in replicate.R in this folder; and
#   B. the eight rebuilt design catalogs of seed_stability/ (site and cluster procedures both redrawn), by the logic
#      of partB_fresh.R in this folder (starts = that catalog's balance-and-low-flux site pool).
# For each design it writes a table in the format that stronger_designs/all_pools.R lines 57-76 give
# grid/site_allocations.csv: designs "raw" (the 40 starts) and "local_search" (the 40 search results), each with its
# complements, one row per signature in sorted order. A signature that occurs twice keeps two rows at 1/80 each,
# so that every table has 80 rows of probability 1/80 per design (the calibration samples the 80 rows uniformly).
# Controls: the candidate-seed-20260610 table must equal the deposited grid/site_allocations.csv for "raw" and
# "local_search"; every build summary must equal the builds of replicate.R and partB_fresh.R
# (candidate_sets/rep_build.csv, rebuilt_catalogs/partB_fresh_build.csv).
# Paths set for stronger_designs/candidate_spread/ on 7 December 2026; the computation is unchanged.
# Usage, from this folder, after replicate.R and partB_fresh.R: Rscript --vanilla build_designs.R OUTDIR
#   (run_all.zsh: OUTDIR = designs). The package root is found from this script's location.
args <- commandArgs(trailingOnly=TRUE); stopifnot(length(args)==1L)
outdir <- normalizePath(args[1], mustWork=TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
here <- dirname(normalizePath(script)); pkg <- normalizePath(file.path(here, "../../.."))
runs <- file.path(pkg, "reframe_runs")
setTimeLimit(elapsed=900)
t0 <- proc.time()[["elapsed"]]
say <- function(...) { cat(sprintf("[%6.1fs] ", proc.time()[["elapsed"]]-t0), sprintf(...), "\n", sep=""); flush.console() }
signature <- function(x) paste(as.integer(x), collapse="")        # all_pools.R line 57
support <- function(design, a) {                                    # all_pools.R lines 62-64, rows kept at 1/80
  whole <- cbind(a, 1-a)
  signatures <- apply(whole, 2, signature)
  mass <- table(signatures)/ncol(whole)
  k <- as.integer(round(as.numeric(mass)*ncol(whole)))
  stopifnot(sum(k)==80L)
  data.frame(design, signature=rep(names(mass), k), probability=1/80)
}
table_for <- function(starts, result) rbind(support("raw", starts), support("local_search", result))

# ---- A. setup copied by evaluation from crossover_check/run.R, as stronger.R does
setwd(file.path(runs, "crossover_check"))
q <- readLines("run.R"); lo <- grep("^pkg <-", q); hi <- grep("^# Verify the C", q) - 1
stopifnot(length(lo)==1, length(hi)==1)
eval(parse(text=q[lo:hi]))
setwd(file.path(runs, "stronger_designs")); Rcpp::sourceCpp("search.cpp")
dd <- log(.5); cc <- .35
site_weights <- function(a) { r <- qr.resid(qr(site_X),a); sweep(r,2,colSums(r*r),"/") }
calc <- function(a) {
  ex <- a*(C$G%*%(1-a))+(1-a)*(C$G%*%a)
  s <- 1-exp(-ex/C$kappa); w <- site_weights(a)
  coef <- colSums(w*(a+cc*s*(1-2*a)))*dd
  list(E=ex,s=s,w=w,bias=coef-dd,balance=apply(a,2,S$bal_score),mean_exposure=colMeans(s))
}
seedsA <- c(20260610,101,202,303,404,505,606,707)
designs <- list(); rowsA <- list()
for (seed in seedsA) {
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
  id <- sprintf("A_%d", seed)
  designs[[id]] <- list(kind="A", seed=seed, starts=a[,raw], result=optimized)
  rowsA[[id]] <- data.frame(id, seed=seed, starts=ncol(optimized), distinct=nrow(unique(t(optimized))),
                            mean_balance=mean(z$balance), mean_exposure=mean(z$mean_exposure),
                            fair_noise_free_bias=mean(z$bias))
  say("A: candidate seed %d built", seed)
}
rowsA <- do.call(rbind, rowsA)
ref <- read.csv(file.path(here, "candidate_sets/rep_build.csv"))
m <- match(rowsA$seed, ref$seed); stopifnot(!anyNA(m))
dA <- max(abs(as.matrix(rowsA[c("mean_balance","mean_exposure","fair_noise_free_bias")]) -
              as.matrix(ref[m, c("mean_balance","mean_exposure","fair_noise_free_bias")])))
stopifnot(dA < 1e-12, identical(as.integer(rowsA$distinct), as.integer(ref$distinct[m])))
say("A: all eight builds equal candidate_sets/rep_build.csv (largest difference %.3g)", dA)

# ---- B. the eight rebuilt catalogs, as partB_fresh.R does
setwd(file.path(runs, "seed_stability")); source("inputs.R")
rowsB <- list()
for (i in 1:8) {
  I <- get_inputs(i)
  r <- with(I, {
    site_X <- model.matrix(~factor(v$strat)+b)
    calcB <- function(a) {
      ex <- a*(C$G%*%(1-a))+(1-a)*(C$G%*%a); s <- 1-exp(-ex/C$kappa)
      r <- qr.resid(qr(site_X),a); w <- sweep(r,2,colSums(r*r),"/")
      list(E=ex,s=s,w=w,bias=colSums(w*(a+cc*s*(1-2*a)))*dd-dd,
           balance=apply(a,2,S$bal_score),mean_exposure=colMeans(s))
    }
    f <- calcB(S$A); raw_flux <- 2*colSums(S$A*(C$G%*%(1-S$A)))
    raw <- head(order(rank(f$balance)+rank(raw_flux)),40)
    same_as_crr <- identical(raw, S$CRR_pool)
    starts <- S$A[, S$CRR_pool]; storage.mode(starts) <- "double"
    opt <- improve_allocations(starts, C$G, S$covmat, as.integer(S$v$strat))
    z <- calcB(opt); z0 <- calcB(starts)
    stopifnot(all(z$mean_exposure<=z0$mean_exposure+1e-10), all(z$balance<=z0$balance+1e-10),
              all(rowsum(opt,S$v$strat)==rowsum(starts,S$v$strat)))
    list(starts=starts, opt=opt,
         row=data.frame(catalogue=i, crr_recomputed_identical=same_as_crr, distinct=nrow(unique(t(opt))),
                        start_mean_exposure=mean(z0$mean_exposure), mean_exposure=mean(z$mean_exposure),
                        mean_balance=mean(z$balance), fair_noise_free_bias=mean(z$bias)))
  })
  id <- sprintf("B_cat%d", i)
  designs[[id]] <- list(kind="B", catalogue=i, starts=r$starts, result=r$opt)
  rowsB[[id]] <- cbind(id, r$row)
  say("B: rebuilt catalog %d built", i)
}
rowsB <- do.call(rbind, rowsB)
ref <- read.csv(file.path(here, "rebuilt_catalogs/partB_fresh_build.csv"))
m <- match(rowsB$catalogue, ref$catalogue); stopifnot(!anyNA(m))
cols <- c("start_mean_exposure","mean_exposure","mean_balance","fair_noise_free_bias")
dB <- max(abs(as.matrix(rowsB[cols]) - as.matrix(ref[m, cols])))
stopifnot(dB < 1e-12, identical(as.integer(rowsB$distinct), as.integer(ref$distinct[m])))
say("B: all eight builds equal rebuilt_catalogs/partB_fresh_build.csv (largest difference %.3g)", dB)

# ---- tables, and the control against the deposited table
for (id in names(designs)) {
  d <- designs[[id]]
  write.csv(table_for(d$starts, d$result), file.path(outdir, sprintf("%s_site_allocations.csv", id)), row.names=FALSE)
}
dep <- read.csv(file.path(runs, "stronger_designs/grid/site_allocations.csv"), colClasses=c("character","character","numeric"))
mine <- read.csv(file.path(outdir, "A_20260610_site_allocations.csv"), colClasses=c("character","character","numeric"))
for (des in c("raw","local_search")) {
  x <- dep[dep$design==des,]; y <- mine[mine$design==des,]
  stopifnot(identical(x$signature, y$signature), identical(x$probability, y$probability))
}
say("control: the candidate-seed-20260610 table equals the deposited grid/site_allocations.csv, row for row, for raw and local_search")
saveRDS(designs, file.path(outdir, "designs.rds"))
write.csv(rowsA, file.path(outdir, "build_A.csv"), row.names=FALSE)
write.csv(rowsB, file.path(outdir, "build_B.csv"), row.names=FALSE)
say("written: 16 allocation tables, designs.rds, build_A.csv, build_B.csv")
