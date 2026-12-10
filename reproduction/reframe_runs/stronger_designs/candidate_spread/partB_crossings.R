#!/usr/bin/env Rscript
# Part B: both sides redrawn. For catalogue i (1..8) from seed_stability/, get_inputs(i) (sourced
# from ../../seed_stability/inputs.R) rebuilds site and cluster pools; the 40 starts are that catalogue's CRR
# (balance + low flux) site pool; same search (search.cpp); compare on the 29-strength grid vs its nine cluster pools.
# Usage, from this folder: Rscript --vanilla partB_crossings.R OUTDIR [WORKERS]   (run_all.zsh: OUTDIR = rebuilt_catalogs)
# Claude (Opus 5.5), 7 December 2026, from a 100-batch script of 5 December that is not part of this deposit:
# the 29-strength grid of all_pools.R and crossings_redraw.R instead of 0.35 alone, 100 batches of 200, outcome
# seeds 97000000+100000*i+1000*s+batch, a 25-minute cap. Output columns as in crossings_redraw.R, so that the
# crossing rule of crossings_summary.R applies unchanged. Paths set for stronger_designs/candidate_spread/ the
# same day; the package root is found from this script's location.
args <- commandArgs(trailingOnly=TRUE)
outdir <- normalizePath(args[1], mustWork=TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
pkg <- normalizePath(file.path(dirname(normalizePath(script)), "../../.."))
workers <- if (length(args) >= 2) as.integer(args[2]) else 4L
stopifnot(workers <= 4L)
setTimeLimit(elapsed=1500)
xgrid <- c(seq(0,.6,by=.025), .7, .8, .9, 1)
runs <- file.path(pkg, "reframe_runs")
t0 <- proc.time()[["elapsed"]]
say <- function(...) { cat(sprintf("[%6.1fs] ", proc.time()[["elapsed"]]-t0), sprintf(...), "\n", sep=""); flush.console() }
setwd(file.path(runs, "stronger_designs")); Rcpp::sourceCpp("search.cpp", cacheDir=file.path(tempdir(),"rcpp"))
setwd(file.path(runs, "seed_stability"))
Rcpp::sourceCpp("../crossover_check/direct.cpp", cacheDir=file.path(tempdir(),"rcpp"))
source("inputs.R")
x <- readRDS("catalogues/seed_01.rds"); cat("str(seed_01.rds, max.level=1):\n"); str(x, max.level=1); rm(x)
dd <- log(.5); cc <- .35
all_out <- list(); build <- list()
for (i in 1:8) {
  I <- get_inputs(i)
  with(I, {
    site_X <- model.matrix(~factor(v$strat)+b)
    calc <- function(a) {
      ex <- a*(C$G%*%(1-a))+(1-a)*(C$G%*%a); s <- 1-exp(-ex/C$kappa)
      r <- qr.resid(qr(site_X),a); w <- sweep(r,2,colSums(r*r),"/")
      list(E=ex,s=s,w=w,bias=colSums(w*(a+cc*s*(1-2*a)))*dd-dd,
           balance=apply(a,2,S$bal_score),mean_exposure=colMeans(s))
    }
    f <- calc(S$A); raw_flux <- 2*colSums(S$A*(C$G%*%(1-S$A)))
    raw <- head(order(rank(f$balance)+rank(raw_flux)),40)
    same_as_crr <- identical(raw, S$CRR_pool)
    starts <- S$A[, S$CRR_pool]; storage.mode(starts) <- "double"
    opt <- improve_allocations(starts, C$G, S$covmat, as.integer(S$v$strat))
    z <- calc(opt); z0 <- calc(starts)
    stopifnot(all(z$mean_exposure<=z0$mean_exposure+1e-10), all(z$balance<=z0$balance+1e-10),
              all(rowsum(opt,S$v$strat)==rowsum(starts,S$v$strat)))
    clusters <- names(C$pools); stopifnot(length(clusters)==9L, all(clusters %in% names(pool)))
    build[[i]] <<- data.frame(catalogue=i, crr_recomputed_identical=same_as_crr, distinct=nrow(unique(t(opt))),
      start_mean_exposure=mean(z0$mean_exposure), mean_exposure=mean(z$mean_exposure),
      mean_balance=mean(z$balance), fair_noise_free_bias=mean(z$bias), clusters=paste(clusters,collapse=" "))
    A2 <- cbind(arm, opt); W2 <- cbind(weights, z$w); i2 <- cbind(inv, 1/z$E); s2 <- cbind(sat, z$s)
    p <- pool[clusters]; cd <- cdf[clusters]
    p[["local_search"]] <- ncol(arm)+seq_len(40); cd[["local_search"]] <- seq_len(40)/40
    jobs <- expand.grid(structure=1:3, batch=1:100)
    res <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
      s <- jobs$structure[j]; batch <- jobs$batch[j]
      seed <- 97000000L + 100000L*i + 1000L*s + batch
      set.seed(seed)
      x <- run_batch(200L, A2, W2, i2, s2, C$G, roots[[s]], b, as.integer(v$N), nd, p, cd, xgrid)
      e <- attr(x,"bias")
      key <- expand.grid(design=names(p), strength=xgrid, stringsAsFactors=FALSE)
      data.frame(catalog=i, cand_seed=i, structure=names(roots)[s], batch, seed, key,
                 mse=as.vector(apply(x[,,,2],2:3,mean)), bias=as.vector(apply(e[,,,2],2:3,mean)))
    }, mc.cores=workers, mc.set.seed=FALSE)
    stopifnot(all(vapply(res, is.data.frame, TRUE)))
    all_out[[i]] <<- do.call(rbind,res)
  })
  say("catalogue %d done", i)
}
write.csv(do.call(rbind,build), file.path(outdir,"partB_crossings_build.csv"), row.names=FALSE)
con <- gzfile(file.path(outdir,"crossing_batches.csv.gz"),"wt"); write.csv(do.call(rbind,all_out),con,row.names=FALSE); close(con)
say("partB crossings written")
