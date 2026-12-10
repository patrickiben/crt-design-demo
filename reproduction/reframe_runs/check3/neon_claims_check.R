#!/usr/bin/env Rscript
# 2026-12-02. Recomputes two statistical claims in Neon's assessment (check3/ASSESSMENT_SIM_REJECTION_AND_CLAUDE_REFRAME.md).
# Part A: four cluster-level estimators on the same simulated trials. Part B: exact variance ratios for the site-level analyses.
# Setup lines are evaluated verbatim from the step 3 cluster script and the step 2 site script. The package is only read.
suppressWarnings(suppressMessages(library(parallel))); options(width = 200)
P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P)); Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = "check3", CCR_CELLS = "all")
src <- function(file, lines, vs, rng) { Sys.setenv(CCR_VARSTRUCT = vs, CCR_RANGE_KM = rng); e <- new.env(); suppressWarnings(eval(parse(text = readLines(file)[lines]), e)); e }
sink(tempfile()); Cs <- src("step3/icc_objectives_step3.R", 19:92, "site", "NA"); C50 <- src("step3/icc_objectives_step3.R", 19:92, "spatial", "50"); S <- src("step2/icc_site_step2.R", 12:54, "iid", "NA"); sink()
tau <- sqrt(0.05 * (pi^2 / 3) / 0.95)
est4 <- function(E, y, a, cl) { v <- E$v; el <- log((y + .5) / (v$N - y + .5)); p0 <- qlogis(v$p0); st <- factor(v$strat)
  r <- residuals(lm(el ~ st + p0)); rc <- tapply(r, cl, mean); ac <- tapply(a, cl, function(x) x[1]); sc <- tapply(as.integer(st), cl, function(x) x[1])
  stopifnot(all(tapply(as.integer(st), cl, function(x) length(unique(x))) == 1))
  elc <- tapply(el, cl, mean); p0c <- tapply(p0, cl, mean)
  ta <- t.test(rc[ac == 1], rc[ac == 0], var.equal = TRUE); tb <- t.test(rc[ac == 1], rc[ac == 0], var.equal = FALSE)
  m3 <- summary(lm(rc ~ ac + factor(sc)))$coefficients; m4 <- summary(lm(elc ~ ac + factor(sc) + p0c))$coefficients
  c(ta$estimate[1] - ta$estimate[2], ta$p.value, tb$estimate[1] - tb$estimate[2], tb$p.value, m3["ac", 1], m3["ac", 4], m4["ac", 1], m4["ac", 4]) }
cell <- function(E, lab, pn, delta, cc, nrep, seed) { set.seed(seed); M <- matrix(NA_real_, nrep, 8)
  for (r in 1:nrep) { j <- E$draw(pn); a <- E$A_ds[, j]; cl <- E$CL[, j]; sim <- E$simulate_outcomes(a, cl, delta, cc, tau); M[r, ] <- est4(E, sim$y, a, cl) }
  nm <- c("a_deposited_two_stage", "b_Welch_on_residuals", "c_stratified_on_residuals", "d_cluster_ANCOVA")
  do.call(rbind, lapply(1:4, function(k) data.frame(structure = lab, pool = pn, delta = round(delta, 4), c = cc, estimator = nm[k],
    bias = round(mean(M[, 2*k - 1]) - delta, 4), rmse = round(sqrt(mean((M[, 2*k - 1] - delta)^2)), 4), reject = round(mean(M[, 2*k] < 0.05), 4), nrep = nrep))) }
grid <- rbind(expand.grid(lab = "independent", pn = c("FULL", "SR-K8", "SR-cluster"), delta = c(0, log(0.5)), cc = 0, stringsAsFactors = FALSE),
              expand.grid(lab = "independent", pn = c("FULL", "SR-K8", "SR-cluster"), delta = log(0.5), cc = 0.35, stringsAsFactors = FALSE),
              expand.grid(lab = "50km", pn = c("FULL", "SR-K8", "SR-cluster"), delta = 0, cc = 0, stringsAsFactors = FALSE))
NREP <- 4000; T0 <- Sys.time()
res <- mclapply(seq_len(nrow(grid)), function(k) with(grid[k, ], cell(if (lab == "50km") C50 else Cs, lab, pn, delta, cc, NREP, 660000 + k)), mc.cores = 12, mc.preschedule = FALSE)
stopifnot(all(vapply(res, is.data.frame, logical(1)))); A <- do.call(rbind, res); write.csv(A, "check3/neon_cluster_estimators.csv", row.names = FALSE)
cat(sprintf("PART A: four cluster-level estimators, %d replicates per cell, %.0f s. Monte Carlo error of a rejection rate near 0.05: %.4f\n", NREP, as.numeric(difftime(Sys.time(), T0, units = "secs")), sqrt(0.05 * 0.95 / NREP)))
w <- function(d, col) { x <- reshape(d[, c("pool", "estimator", col)], idvar = "estimator", timevar = "pool", direction = "wide"); names(x) <- sub(paste0(col, "."), "", names(x), fixed = TRUE); x }
cat("\nType I error, independent sites, c = 0, no effect:\n"); print(w(A[A$structure == "independent" & A$delta == 0, ], "reject"), row.names = FALSE)
cat("\nType I error, half the variance shared at 50 km, c = 0, no effect:\n"); print(w(A[A$structure == "50km", ], "reject"), row.names = FALSE)
cat("\nBias, independent sites, c = 0, effect log 0.5:\n"); print(w(A[A$structure == "independent" & A$delta != 0 & A$c == 0, ], "bias"), row.names = FALSE)
cat("\nPower, independent sites, c = 0, effect log 0.5:\n"); print(w(A[A$structure == "independent" & A$delta != 0 & A$c == 0, ], "reject"), row.names = FALSE)
cat("\nRMSE, independent sites, c = 0, effect log 0.5:\n"); print(w(A[A$structure == "independent" & A$delta != 0 & A$c == 0, ], "rmse"), row.names = FALSE)
cat("\nBias, independent sites, c = 0.35, effect log 0.5:\n"); print(w(A[A$c == 0.35, ], "bias"), row.names = FALSE)
cat("\nRMSE, independent sites, c = 0.35, effect log 0.5:\n"); print(w(A[A$c == 0.35, ], "rmse"), row.names = FALSE)
cat("\nPower, independent sites, c = 0.35, effect log 0.5:\n"); print(w(A[A$c == 0.35, ], "reject"), row.names = FALSE)
cat("\nNeon's table (FULL, 2,000 replicates): Type I 0.0570 / 0.0505 / 0.0455 / 0.0425; bias +0.0184 / +0.0184 / +0.0184 / -0.0027; power 0.943 / 0.924 / 0.928 / 0.893; 50 km Type I 0.0620 / 0.0495 / 0.0470 / 0.0445\n")

cat("\n\nPART B: exact ratio of the true variance of the site-level estimate to the expected least-squares variance, latent part only,\n")
cat("with correlation 0.5 * exp(-d / range) + 0.5 * I between sites. Ratio 1 means the standard error is right.\n")
n <- S$n; l0 <- qlogis(S$v$p0)
one <- function(a, type, Sigma) { X <- cbind(1, a, as.integer(S$v$strat == 2), l0)
  Xg <- S$G * outer(a, a, "!="); Ex <- rowSums(Xg); s <- 1 - exp(-Ex / S$kappa); lbar <- ifelse(Ex > 0, (Xg %*% l0)[, 1] / Ex, l0); keep <- rep(TRUE, n)
  if (type == "corezone") keep <- s <= quantile(s, 0.70)
  if (type == "adjusted") X <- cbind(X, s, a * s, s * (lbar - l0))
  X <- X[keep, , drop = FALSE]; Sg <- Sigma[keep, keep]; XtXi <- solve(crossprod(X)); cv <- (XtXi %*% t(X))[2, ]; M <- diag(nrow(X)) - X %*% XtXi %*% t(X)
  c(sum(cv * (Sg %*% cv)), sum(diag(M %*% Sg)) / (nrow(X) - ncol(X)) * XtXi[2, 2]) }
set.seed(3); pools <- list(SR = sample(S$SR_pool, 1500), CR = S$CR_pool, CRR = S$CRR_pool)
for (rng in c(10, 50)) { Sigma <- 0.5 * exp(-S$D / rng) + 0.5 * diag(n)
  out <- do.call(rbind, lapply(names(pools), function(d) do.call(rbind, lapply(c("naive", "corezone", "adjusted"), function(ty) {
    r <- t(vapply(pools[[d]], function(j) one(S$A[, j], ty, Sigma), c(0, 0))); ratio <- mean(r[, 1]) / mean(r[, 2])
    data.frame(range_km = rng, design = d, analysis = ty, allocations = length(pools[[d]]), ratio = round(ratio, 3), mean_of_ratios = round(mean(r[, 1] / r[, 2]), 3), approx_type1 = round(2 * pnorm(-1.96 / sqrt(ratio)), 3)) }))))
  print(out, row.names = FALSE) }
cat("Neon's table at 50 km (ratio, approximate Type I): SR 0.990 (0.049) / 1.424 (0.100) / 1.913 (0.153); two-criterion 1.089 (0.061) / 1.748 (0.136) / 2.466 (0.209)\n")
cat("Simulated Type I at 50 km (step 2): SR 0.047 / 0.094 / 0.107; balance only 0.054 / 0.098 / 0.119; two-criterion 0.063 / 0.118 / 0.162\n")
