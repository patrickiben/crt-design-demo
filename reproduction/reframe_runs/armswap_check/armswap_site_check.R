#!/usr/bin/env Rscript
# 2026-12-02. The site design selected for balance and low exposure (CRR) carries a small baseline tilt (armswap_metric_check.R,
# section 2). This measures its reach if every site design is corrected as the cluster pools were (subtract the noise-free
# bias with no effect): the site rows, the crossover, the RMSE comparison, and the mass check. Predictions:
# out/CLAIMS_TO_TEST_site_before_run.txt. Run from the reframe folder with PKG set. No simulation; the package is only read.
options(width = 200); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = tempdir())
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
src <- function(file, lines) { e <- new.env(); eval(parse(text = readLines(file)[lines]), e); e }
S <- src("step2/icc_site_step2.R", 12:54); f4 <- function(x) formatC(x, format = "f", digits = 4)
L0 <- qlogis(S$v$p0); strat <- factor(S$v$strat)
eta <- function(E, a, delta, cc = 0.35) { eta0 <- L0 + delta * a; X <- E$G * outer(a, a, function(x, y) as.numeric(x != y)); Ex <- rowSums(X)
  s <- 1 - exp(-Ex / E$kappa); eb <- ifelse(Ex > 0, (X %*% eta0)[, 1] / Ex, eta0); list(eta = (1 - cc * s) * eta0 + cc * s * eb, s = s) }
ols <- function(E, a, delta, core = FALSE) { o <- eta(E, a, delta); d <- data.frame(el = o$eta, arm = a, strat = strat, p0 = L0)
  if (core) d <- d[o$s <= quantile(o$s, 0.70), ]; coef(lm(el ~ arm + strat + p0, d))[["arm"]] - delta }
pools <- list(SR = S$SR_pool, CR = S$CR_pool, CRR = S$CRR_pool)

# ---- 1. Noise-free site bias at c = 0.35, as drawn and with the labels flipped, with no effect and with the effect ----
cat("== 1. Noise-free site least-squares bias at c = 0.35 (mean over each pool), as drawn and with the arm labels flipped\n")
nf <- do.call(rbind, lapply(names(pools), function(p) do.call(rbind, lapply(c(FALSE, TRUE), function(core) { idx <- pools[[p]]
  g <- function(delta, flip) mean(vapply(idx, function(j) { a <- S$A[, j]; ols(S, if (flip) 1 - a else a, delta, core) }, 0))
  data.frame(design = p, estimator = if (core) "corezone" else "naive", null_drawn = g(0, FALSE), null_flip = g(0, TRUE),
             eff_drawn = g(log(0.5), FALSE), eff_flip = g(log(0.5), TRUE)) }))))
nf$fair_minus_drawn <- (nf$eff_drawn + nf$eff_flip) / 2 - nf$eff_drawn
nf$additivity_gap <- nf$fair_minus_drawn + nf$null_drawn
print(data.frame(nf[1:2], lapply(nf[3:8], f4)), row.names = FALSE)
cat(sprintf("largest |additivity gap| (fair-coin change with the effect plus the no-effect bias as drawn): %s\n", f4(max(abs(nf$additivity_gap)))))
art <- setNames(nf$null_drawn, paste(nf$design, nf$estimator))

# ---- 2. Site rows at c = 0.35, effect log 0.5, as simulated and with the tilt removed (bias and RMSE) ----
cat("\n== 2. Site rows, c = 0.35, effect log 0.5: bias and RMSE as simulated and with the no-effect bias subtracted\n")
dep <- rd(file.path(P, "supporting/PROPOSED_icc_site_MAP.csv")); dep <- dep[abs(dep$icc - 0.05) < 1e-9, ]
site <- list(none = dep, k10 = rd("step2/out/step2_site_spatial_spatial_range10_nrep1000.csv"), k50 = rd("step2/out/step2_site_spatial_spatial_range50_nrep1000.csv"))
sr <- do.call(rbind, lapply(names(site), function(s) { x <- site[[s]]; x <- x[abs(x$c - 0.35) < 1e-9 & abs(x$delta - log(0.5)) < 1e-3 &
    x$design %in% names(pools) & x$estimator %in% c("naive", "corezone"), ]
  b_c <- x$bias_lm - art[paste(x$design, x$estimator)]
  data.frame(structure = s, design = x$design, estimator = x$estimator, bias = x$bias_lm, bias_corrected = b_c, rmse = x$rmse_lm,
             rmse_corrected = sqrt(x$rmse_lm^2 - x$bias_lm^2 + b_c^2), power = x$reject_lm) }))
sr <- sr[order(sr$estimator != "naive", match(sr$design, names(pools)), match(sr$structure, names(site))), ]
print(data.frame(sr[1:3], lapply(sr[4:8], f4)), row.names = FALSE)
for (e in c("naive", "corezone")) for (p in names(pools)) { x <- sr[sr$estimator == e & sr$design == p, ]
  cat(sprintf("%-8s %-3s bias across structures: simulated %s to %s, corrected %s to %s\n", e, p, f4(min(x$bias)), f4(max(x$bias)), f4(min(x$bias_corrected)), f4(max(x$bias_corrected)))) }

# ---- 3. Cluster rows with the artifact subtracted (as in armswap_check.R, section 4) and the crossover with both corrected ----
cfiles <- list(none = c("step4/out/step4_cluster_site_ladder_rangenone_nrep1500.csv", "step4/out/step4_cluster_site_c0_rangenone_nrep1500.csv"),
               k10 = "step4/out/step4_cluster_spatial_spatial_range10_nrep1500.csv", k50 = "step4/out/step4_cluster_spatial_spatial_range50_nrep1500.csv")
cart <- with(rd("armswap_check/out/pools_complement_tilt_noisefree.csv"), setNames(nf_null_drawn, pool))
cat("\n== 3. Crossover strength (as in armswap_check.R, section 5) with the cluster bias corrected, and the site bias as simulated or corrected\n")
cl <- list()
for (s in names(cfiles)) { d <- do.call(rbind, lapply(cfiles[[s]], rd)); d <- d[d$estimator == "naive" & abs(d$delta - log(0.5)) < 1e-3 & d$pool %in% names(cart), ]
  e <- do.call(rbind, lapply(names(cart), function(pn) { a0 <- d[d$pool == pn & abs(d$c) < 1e-9, ]; a35 <- d[d$pool == pn & abs(d$c - 0.35) < 1e-9, ]
    stopifnot(nrow(a0) == 1, nrow(a35) == 1)
    data.frame(pool = pn, b0 = a0$bias_anc, v0 = a0$rmse_anc^2 - a0$bias_anc^2, b35c = a35$bias_anc - cart[[pn]], rmse35c = sqrt(a35$rmse_anc^2 - a35$bias_anc^2 + (a35$bias_anc - cart[[pn]])^2)) }))
  cl[[s]] <- e
  for (sd_ in c("SR", "CRR")) { x <- site[[s]][site[[s]]$design == sd_ & site[[s]]$estimator == "naive" & abs(site[[s]]$delta - log(0.5)) < 1e-3, ]
    bs <- x$bias_lm[abs(x$c - 0.35) < 1e-9]; z0 <- x[abs(x$c) < 1e-9, ]; vs <- z0$rmse_lm^2 - z0$bias_lm^2; stopifnot(length(bs) == 1, nrow(z0) == 1)
    cx <- function(bsite) mapply(function(b0, b35, vc) { f <- function(zz) (bsite * zz / 0.35)^2 + vs - (b0 + (b35 - b0) * zz / 0.35)^2 - vc
      if (f(0) < 0 && f(0.7) > 0) uniroot(f, c(0, 0.7))$root else if (f(0) >= 0) 0 else NA }, e$b0, e$b35c, e$v0)
    o1 <- cx(bs); o2 <- cx(bs - art[[paste(sd_, "naive")]])
    cat(sprintf("%-4s against %-3s: site bias as simulated %.2f to %.2f | site bias corrected %.2f to %.2f\n", s, sd_, min(o1), max(o1), min(o2), max(o2))) } }

# ---- 4. RMSE: the largest cluster RMSE (corrected) against the smallest site RMSE (as simulated and corrected) ----
cat("\n== 4. Largest unadjusted cluster RMSE (artifact subtracted) against the smallest site RMSE, unadjusted or most exposed excluded\n")
for (s in names(site)) { x <- sr[sr$structure == s, ]
  cat(sprintf("%-4s largest cluster %s | smallest site: simulated %s (%s %s), corrected %s (%s %s)\n", s, f4(max(cl[[s]]$rmse35c)),
    f4(min(x$rmse)), x$design[which.min(x$rmse)], x$estimator[which.min(x$rmse)], f4(min(x$rmse_corrected)),
    x$design[which.min(x$rmse_corrected)], x$estimator[which.min(x$rmse_corrected)])) }

# ---- 5. Mass check: the site rows with each version's tilt removed (same seed and draws as mass_check_ancova.R) ----
cat("\n== 5. Mass check: noise-free unadjusted site bias at c = 0.35 with the no-effect bias of each version's pool subtracted\n")
mk <- function(E, dens) { G <- outer(dens, dens) / (E$Dfloor^2); diag(G) <- 0; list(v = E$v, G = G, kappa = 0.5 * rowSums(G)) }
set.seed(2); sr500 <- sample(S$SR_pool, 500)
versions <- c(list(examined_counts = S$v$dens, equal_masses = rep(1, nrow(S$v))), setNames(lapply(1:20, function(i) sample(S$v$dens)), paste0("shuffle_", 1:20)))
old <- rd("mass_check_ancova/out/part2_mass_versions.csv"); fair <- rd("armswap_check/out/mass_versions_fair_coin.csv")
stopifnot(identical(old$version, names(versions)), identical(fair$version, names(versions)))
ms <- do.call(rbind, lapply(names(versions), function(vn) { Es <- mk(S, versions[[vn]])
  flux <- 2 * colSums(S$A * (Es$G %*% (1 - S$A))); crr <- order(rank(S$bal_vec) + rank(flux))[1:40]
  g <- function(idx, delta) mean(vapply(idx, function(j) ols(Es, S$A[, j], delta), 0))
  data.frame(version = vn, SR = g(sr500, log(0.5)), SR_null = g(sr500, 0), CRR = g(crr, log(0.5)), CRR_null = g(crr, 0)) }))
dif <- max(abs(ms$SR - old$SR), abs(ms$CRR - old$CRR_rechosen)); cat(sprintf("reproduces part2_mass_versions.csv (SR and re-chosen CRR): largest difference %.2e\n", dif)); stopifnot(dif < 1e-12)
ms$SR_c <- ms$SR - ms$SR_null; ms$CRR_c <- ms$CRR - ms$CRR_null
clmax <- apply(as.matrix(fair[, c("anc_clusters_all_fair", "anc_clusters_K8_fair", "anc_clusters_FULL_fair")]), 1, max)
print(data.frame(version = ms$version, SR = f4(ms$SR), SR_corrected = f4(ms$SR_c), CRR = f4(ms$CRR), CRR_null = f4(ms$CRR_null), CRR_corrected = f4(ms$CRR_c), largest_cluster_fair = f4(clmax)), row.names = FALSE)
cat(sprintf("simple randomization: %s to %s as drawn, %s to %s corrected; re-chosen CRR: %s to %s as drawn, %s to %s corrected\n",
  sprintf("%.3f", min(ms$SR)), sprintf("%.3f", max(ms$SR)), sprintf("%.3f", min(ms$SR_c)), sprintf("%.3f", max(ms$SR_c)),
  sprintf("%.3f", min(ms$CRR)), sprintf("%.3f", max(ms$CRR)), sprintf("%.3f", min(ms$CRR_c)), sprintf("%.3f", max(ms$CRR_c))))
cat(sprintf("smallest gap, re-chosen CRR minus the largest fair-coin cluster row, over the 22 versions: as drawn %.3f, corrected %.3f (versions below: %d)\n",
  min(ms$CRR - clmax), min(ms$CRR_c - clmax), sum(ms$CRR_c - clmax <= 0)))
write.csv(nf, "armswap_check/out/site_noisefree_null_and_flip.csv", row.names = FALSE)
write.csv(sr, "armswap_check/out/site_rows_corrected.csv", row.names = FALSE)
write.csv(ms, "armswap_check/out/mass_versions_site_corrected.csv", row.names = FALSE)
