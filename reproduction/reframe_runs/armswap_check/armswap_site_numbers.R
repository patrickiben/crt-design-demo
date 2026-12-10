#!/usr/bin/env Rscript
# 2026-12-02. Numbers for applying the fair-coin correction to the site rows of the text (Patrick, via Neon: option 1).
# Reads out/site_rows_corrected.csv and out/site_noisefree_null_and_flip.csv (armswap_site_check.R) and the site files.
# Full digits, so that nothing is rounded twice; and the RMSE of the exposure-adjusted analysis against the corrected
# unadjusted site RMSE, design by design. Run from the reframe folder with PKG set.
options(width = 200, digits = 10); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
sr <- rd("armswap_check/out/site_rows_corrected.csv"); f6 <- function(x) formatC(x, format = "f", digits = 6)
cat("== 1. Corrected site bias and RMSE, full digits (c = 0.35, effect log 0.5)\n")
print(data.frame(sr[1:3], bias = f6(sr$bias), bias_corrected = f6(sr$bias_corrected), rmse = f6(sr$rmse), rmse_corrected = f6(sr$rmse_corrected)), row.names = FALSE)
for (e in c("naive", "corezone")) { x <- sr[sr$estimator == e, ]
  cat(sprintf("%-8s all designs and structures: corrected bias %s to %s; corrected RMSE %s to %s\n", e, f6(min(x$bias_corrected)), f6(max(x$bias_corrected)), f6(min(x$rmse_corrected)), f6(max(x$rmse_corrected))))
  y <- x[x$design %in% c("SR", "CR"), ]; cat(sprintf("%-8s SR and CR only: corrected bias %s to %s\n", e, f6(min(y$bias_corrected)), f6(max(y$bias_corrected))))
  y <- x[x$structure != "none", ]; cat(sprintf("%-8s shared structures only: corrected bias %s to %s\n", e, f6(min(y$bias_corrected)), f6(max(y$bias_corrected)))) }
cat("\n== 2. Exposure-adjusted site RMSE (no tilt correction needed: noise-free it is unbiased) against the corrected unadjusted RMSE, by design\n")
dep <- rd(file.path(P, "supporting/PROPOSED_icc_site_MAP.csv")); dep <- dep[abs(dep$icc - 0.05) < 1e-9, ]
site <- list(none = dep, k10 = rd("step2/out/step2_site_spatial_spatial_range10_nrep1000.csv"), k50 = rd("step2/out/step2_site_spatial_spatial_range50_nrep1000.csv"))
for (s in names(site)) for (p in c("SR", "CR", "CRR")) { x <- site[[s]]; a <- x[x$design == p & x$estimator == "adjusted" & abs(x$c - 0.35) < 1e-9 & abs(x$delta - log(0.5)) < 1e-3, ]
  u <- sr[sr$structure == s & sr$design == p & sr$estimator == "naive", ]; stopifnot(nrow(a) == 1, nrow(u) == 1)
  cat(sprintf("%-4s %-3s adjusted RMSE %s (bias %s) | unadjusted RMSE simulated %s, corrected %s | adjusted lower than corrected unadjusted: %s\n",
    s, p, f6(a$rmse_lm), f6(a$bias_lm), f6(u$rmse), f6(u$rmse_corrected), a$rmse_lm < u$rmse_corrected)) }
cat("\n== 3. Noise-free exposure-adjusted bias with no effect at c = 0.35, CRR pool (should be zero: the adjustment holds the blend's terms)\n")
src <- function(file, lines) { e <- new.env(); eval(parse(text = readLines(file)[lines]), e); e }
Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = tempdir()); S <- src("step2/icc_site_step2.R", 12:54)
L0 <- qlogis(S$v$p0); strat <- factor(S$v$strat)
per <- vapply(S$CRR_pool, function(j) { a <- S$A[, j]; X <- S$G * outer(a, a, function(x, y) as.numeric(x != y)); Ex <- rowSums(X)
  s <- 1 - exp(-Ex / S$kappa); eb <- ifelse(Ex > 0, (X %*% L0)[, 1] / Ex, L0); el <- (1 - 0.35 * s) * L0 + 0.35 * s * eb
  c(naive = coef(lm(el ~ a + strat + L0))[["a"]], adjusted = coef(lm(el ~ a + strat + L0 + s + s:a + I(s * (eb - L0))))[["a"]]) }, c(naive = 0, adjusted = 0))
cat(sprintf("CRR, 40 allocations: unadjusted mean %s, SD %s, SE of the mean %s; adjusted mean %s, largest |value| %s\n",
  f6(mean(per["naive", ])), f6(sd(per["naive", ])), f6(sd(per["naive", ]) / sqrt(40)), f6(mean(per["adjusted", ])), formatC(max(abs(per["adjusted", ])), format = "e", digits = 2)))
