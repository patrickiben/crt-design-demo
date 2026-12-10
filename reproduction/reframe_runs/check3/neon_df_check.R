#!/usr/bin/env Rscript
# 2026-12-02. Adds two estimators to check3/neon_claims_check.R on the same seeds (so a to d must reproduce exactly):
# (e) the deposited two-stage estimate with the t-test on K - 4 degrees of freedom (K - 2, less one for the stratum and one
#     for baseline risk adjusted in stage 1); (f) the stratified-residual estimate (c) on K - 4 degrees of freedom.
suppressWarnings(suppressMessages(library(parallel))); options(width = 200)
P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P)); Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = "check3", CCR_CELLS = "all")
src <- function(file, lines, vs, rng) { Sys.setenv(CCR_VARSTRUCT = vs, CCR_RANGE_KM = rng); e <- new.env(); suppressWarnings(eval(parse(text = readLines(file)[lines]), e)); e }
sink(tempfile()); Cs <- src("step3/icc_objectives_step3.R", 19:92, "site", "NA"); C50 <- src("step3/icc_objectives_step3.R", 19:92, "spatial", "50"); sink()
tau <- sqrt(0.05 * (pi^2 / 3) / 0.95)
est6 <- function(E, y, a, cl) { v <- E$v; el <- log((y + .5) / (v$N - y + .5)); p0 <- qlogis(v$p0); st <- factor(v$strat)
  r <- residuals(lm(el ~ st + p0)); rc <- tapply(r, cl, mean); ac <- tapply(a, cl, function(x) x[1]); sc <- tapply(as.integer(st), cl, function(x) x[1])
  elc <- tapply(el, cl, mean); p0c <- tapply(p0, cl, mean); K <- length(rc)
  ta <- t.test(rc[ac == 1], rc[ac == 0], var.equal = TRUE); tb <- t.test(rc[ac == 1], rc[ac == 0], var.equal = FALSE)
  m3 <- summary(lm(rc ~ ac + factor(sc)))$coefficients; m4 <- summary(lm(elc ~ ac + factor(sc) + p0c))$coefficients
  c(ta$estimate[1] - ta$estimate[2], ta$p.value, tb$estimate[1] - tb$estimate[2], tb$p.value, m3["ac", 1], m3["ac", 4], m4["ac", 1], m4["ac", 4],
    ta$estimate[1] - ta$estimate[2], 2 * pt(-abs(ta$statistic), K - 4), m3["ac", 1], 2 * pt(-abs(m3["ac", 3]), K - 4), K) }
cell <- function(E, lab, pn, delta, cc, nrep, seed) { set.seed(seed); M <- matrix(NA_real_, nrep, 13)
  for (r in 1:nrep) { j <- E$draw(pn); a <- E$A_ds[, j]; cl <- E$CL[, j]; sim <- E$simulate_outcomes(a, cl, delta, cc, tau); M[r, ] <- est6(E, sim$y, a, cl) }
  nm <- c("a_deposited_two_stage", "b_Welch_on_residuals", "c_stratified_on_residuals", "d_cluster_ANCOVA", "e_deposited_on_K-4_df", "f_stratified_on_K-4_df")
  do.call(rbind, lapply(1:6, function(k) data.frame(structure = lab, pool = pn, delta = round(delta, 4), c = cc, estimator = nm[k],
    bias = round(mean(M[, 2*k - 1]) - delta, 4), rmse = round(sqrt(mean((M[, 2*k - 1] - delta)^2)), 4), reject = round(mean(M[, 2*k] < 0.05), 4), nrep = nrep, K_range = paste(range(M[, 13]), collapse = "-")))) }
grid <- rbind(expand.grid(lab = "independent", pn = c("FULL", "SR-K8", "SR-cluster"), delta = c(0, log(0.5)), cc = 0, stringsAsFactors = FALSE),
              expand.grid(lab = "independent", pn = c("FULL", "SR-K8", "SR-cluster"), delta = log(0.5), cc = 0.35, stringsAsFactors = FALSE),
              expand.grid(lab = "50km", pn = c("FULL", "SR-K8", "SR-cluster"), delta = 0, cc = 0, stringsAsFactors = FALSE))
NREP <- 4000; T0 <- Sys.time()
res <- mclapply(seq_len(nrow(grid)), function(k) with(grid[k, ], cell(if (lab == "50km") C50 else Cs, lab, pn, delta, cc, NREP, 660000 + k)), mc.cores = 12, mc.preschedule = FALSE)
stopifnot(all(vapply(res, is.data.frame, logical(1)))); A <- do.call(rbind, res); write.csv(A, "check3/neon_df_check.csv", row.names = FALSE)
old <- read.csv("check3/neon_cluster_estimators.csv"); k4 <- A[A$estimator %in% unique(old$estimator), names(old)]
cat(sprintf("Same seeds as neon_claims_check.R: estimators a to d reproduce exactly: %s. %d replicates per cell, %.0f s.\n", isTRUE(all.equal(k4, old, check.attributes = FALSE)), NREP, as.numeric(difftime(Sys.time(), T0, units = "secs"))))
w <- function(d, col) { x <- reshape(d[, c("pool", "estimator", col)], idvar = "estimator", timevar = "pool", direction = "wide"); names(x) <- sub(paste0(col, "."), "", names(x), fixed = TRUE); x }
cat("\nType I error, independent sites:\n"); print(w(A[A$structure == "independent" & A$delta == 0, ], "reject"), row.names = FALSE)
cat("\nType I error, 50 km:\n"); print(w(A[A$structure == "50km", ], "reject"), row.names = FALSE)
cat("\nPower, c = 0:\n"); print(w(A[A$structure == "independent" & A$delta != 0 & A$c == 0, ], "reject"), row.names = FALSE)
cat("\nPower, c = 0.35:\n"); print(w(A[A$c == 0.35, ], "reject"), row.names = FALSE)
cat("\nNumbers of clusters drawn per pool:\n"); print(unique(A[, c("pool", "K_range")]), row.names = FALSE)
