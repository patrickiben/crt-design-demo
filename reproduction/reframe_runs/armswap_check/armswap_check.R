#!/usr/bin/env Rscript
# 2026-12-02. Is the composite pool's low bias (Table 1: 0.085 against 0.107 for uniform K = 8, despite higher mean exposure)
# an arm-label artifact? Claims to test are in out/CLAIMS_TO_TEST_before_run.txt. No simulation: counts, baseline tilt, and
# noise-free cluster ANCOVA (validated within 0.009 of the simulated ANCOVA in MASS_CHECK_ANCOVA_RESULT.md), plus the step 4
# simulated cells read from their files. Run from the reframe folder with PKG set. Nothing is downloaded; the package is read only.
options(width = 200); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = tempdir())
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
src <- function(file, lines) { e <- new.env(); eval(parse(text = readLines(file)[lines]), e); e }
C <- src("step2/icc_objectives_step2.R", 19:83)
n <- C$n; L0 <- qlogis(C$v$p0); keys <- apply(C$A_ds, 2, paste, collapse = "")
f4 <- function(x) formatC(x, format = "f", digits = 4)

# ---- noise-free site logit and cluster ANCOVA, with the effect and the contamination strength as arguments ----
eta_nf <- function(a, delta, cc) { eta0 <- L0 + delta * a
  X <- C$G * outer(a, a, function(x, y) as.numeric(x != y)); Ex <- rowSums(X); s <- 1 - exp(-Ex / C$kappa)
  eb <- ifelse(Ex > 0, (X %*% eta0)[, 1] / Ex, eta0); (1 - cc * s) * eta0 + cc * s * eb }
anc_nf <- function(a, cl, delta, cc) { el <- eta_nf(a, delta, cc); strat <- C$v$strat
  both <- all(tapply(a, strat, function(x) length(unique(x))) == 2)
  cd <- data.frame(el = tapply(el, cl, mean), arm = tapply(a, cl, function(x) x[1]), p0 = tapply(L0, cl, mean),
                   strat = factor(tapply(as.integer(factor(strat)), cl, function(x) x[1])))
  stopifnot(sum(cd$arm == 1) >= 2, sum(cd$arm == 0) >= 2)
  fa <- lm(reformulate(c("arm", if (both && nlevels(cd$strat) >= 2) "strat", "p0"), response = "el"), data = cd)
  unname(coef(fa)["arm"]) - delta }
tilt <- function(a) mean(L0[a == 1]) - mean(L0[a == 0])   # treated minus control, mean logit baseline, equal site weights

# ---- 1. Complements, baseline tilt, and noise-free bias, as drawn and with the arm labels flipped by a fair coin ----
cat("== 1. By pool: allocations whose arm-swapped complement is in the same pool; mean baseline tilt (treated minus control,\n")
cat("   logit scale); noise-free ANCOVA bias at c = 0.35 as drawn and with a fair arm-label coin flip (mean of a and 1 - a)\n")
res <- do.call(rbind, lapply(names(C$pools), function(pn) { idx <- C$pools[[pn]]
  comp_in <- sum((vapply(idx, function(j) paste(1 - C$A_ds[, j], collapse = ""), "")) %in% keys[idx])
  w <- if (pn == "SR-FULLmix") { mx <- C$mix; pt <- C$part; (as.numeric(mx[pt[idx]]) / sum(mx)) / as.numeric(table(pt[idx])[pt[idx]]) } else rep(1 / length(idx), length(idx))
  m <- function(fun) sum(w * vapply(idx, fun, 0))
  data.frame(pool = pn, allocations = length(idx), with_complement = comp_in,
    tilt = m(function(j) tilt(C$A_ds[, j])),
    nf_null_drawn = m(function(j) anc_nf(C$A_ds[, j], C$CL[, j], 0, 0.35)),
    nf_null_flip  = m(function(j) 0.5 * (anc_nf(C$A_ds[, j], C$CL[, j], 0, 0.35) + anc_nf(1 - C$A_ds[, j], C$CL[, j], 0, 0.35))),
    nf_eff_drawn  = m(function(j) anc_nf(C$A_ds[, j], C$CL[, j], log(0.5), 0.35)),
    nf_eff_flip   = m(function(j) 0.5 * (anc_nf(C$A_ds[, j], C$CL[, j], log(0.5), 0.35) + anc_nf(1 - C$A_ds[, j], C$CL[, j], log(0.5), 0.35)))) }))
print(cbind(res[1:3], as.data.frame(lapply(res[4:8], f4))), row.names = FALSE)
write.csv(res, "armswap_check/out/pools_complement_tilt_noisefree.csv", row.names = FALSE)

# ---- 2. Step 4 simulated cluster ANCOVA (naive) at no effect: c = 0 and c = 0.35, all three variance structures ----
cat("\n== 2. Simulated cluster ANCOVA bias with no effect (step 4, naive): c = 0, 0.35, and (independent variance only) 0.5, with Monte Carlo standard errors\n")
files <- list(none = c("step4/out/step4_cluster_site_ladder_rangenone_nrep1500.csv", "step4/out/step4_cluster_site_c0_rangenone_nrep1500.csv"),
              k10 = "step4/out/step4_cluster_spatial_spatial_range10_nrep1500.csv", k50 = "step4/out/step4_cluster_spatial_spatial_range50_nrep1500.csv")
mc <- function(b, r, k) sqrt(k / (k - 1)) * sqrt(pmax(r^2 - b^2, 0)) / sqrt(k)
sim <- do.call(rbind, lapply(names(files), function(s) { d <- do.call(rbind, lapply(files[[s]], rd)); d <- d[d$estimator == "naive" & abs(d$delta) < 1e-9, ]
  do.call(rbind, lapply(names(C$pools), function(pn) { g <- function(cc) d[d$pool == pn & abs(d$c - cc) < 1e-9, ]; a0 <- g(0); a35 <- g(0.35)
    stopifnot(nrow(a0) == 1, nrow(a35) == 1)
    a50 <- g(0.5)
    data.frame(structure = s, pool = pn, bias_c0 = a0$bias_anc, mcse_c0 = mc(a0$bias_anc, a0$rmse_anc, a0$n_anc),
               bias_c35 = a35$bias_anc, mcse_c35 = mc(a35$bias_anc, a35$rmse_anc, a35$n_anc),
               bias_c50 = if (nrow(a50) == 1) a50$bias_anc else NA, mcse_c50 = if (nrow(a50) == 1) mc(a50$bias_anc, a50$rmse_anc, a50$n_anc) else NA) })) }))
print(cbind(sim[1:2], as.data.frame(lapply(sim[3:8], f4))), row.names = FALSE)
write.csv(sim, "armswap_check/out/step4_null_bias_by_pool.csv", row.names = FALSE)

# ---- 3. The composite pool: which complements are missing, and how the Euler metric and the composite score differ ----
cat("\n== 3. Composite pool (FULL): each allocation, its complement's rank by composite score among the 331, and the\n")
cat("   standardized Euler metric and composite score of the allocation minus those of its complement (K = 8 only: all 36 splits exist)\n")
FULLi <- C$pools[["FULL"]]; rk <- rank(-C$full_comp, ties.method = "first")
tab <- do.call(rbind, lapply(FULLi, function(j) { ck <- paste(1 - C$A_ds[, j], collapse = ""); jc <- match(ck, keys)
  data.frame(rank = rk[j], partition = C$part[j], tilt = tilt(C$A_ds[, j]), complement_rank = if (is.na(jc)) NA else rk[jc],
    d_euler_minus_complement = if (is.na(jc)) NA else C$rf$d_euler[j] - C$rf$d_euler[jc],
    composite_minus_complement = if (is.na(jc)) NA else C$full_comp[j] - C$full_comp[jc]) }))
tab <- tab[order(tab$rank), ]
print(cbind(tab[1:2], tilt = f4(tab$tilt), complement_rank = tab$complement_rank, d_euler_diff = f4(tab$d_euler_minus_complement),
            composite_diff = f4(tab$composite_minus_complement)), row.names = FALSE)
k8 <- tab[grepl(" 8$", tab$partition), ]
cat(sprintf("FULL allocations at K = 8: %d; complement also in FULL: %d; complement ranked 41 or lower: %d\n", nrow(k8),
  sum(k8$complement_rank <= 40, na.rm = TRUE), sum(k8$complement_rank > 40, na.rm = TRUE)))
cat(sprintf("among those with the complement outside FULL: mean tilt %s; mean Euler difference %s; mean composite difference %s\n",
  f4(mean(k8$tilt[k8$complement_rank > 40])), f4(mean(k8$d_euler_minus_complement[k8$complement_rank > 40])),
  f4(mean(k8$composite_minus_complement[k8$complement_rank > 40]))))
# across all K = 8 allocations: how much of the composite difference between a and 1 - a the Euler metric carries
allk8 <- which(C$rf$k_value == 8); jc <- match(vapply(allk8, function(j) paste(1 - C$A_ds[, j], collapse = ""), ""), keys)
ok <- !is.na(jc); dE <- C$rf$d_euler[allk8[ok]] - C$rf$d_euler[jc[ok]]; dC <- C$full_comp[allk8[ok]] - C$full_comp[jc[ok]]
cat(sprintf("all K = 8 allocations with a complement (%d): composite differs from its complement's in %d; Euler differs in %d;\n", sum(ok), sum(abs(dC) > 1e-12), sum(abs(dE) > 1e-12)))
cat(sprintf("  weight of Euler in the composite %s; correlation of the Euler part (weight x difference) with the composite difference %s\n",
  f4(C$wmet["d_euler"]), f4(cor(C$wmet["d_euler"] * dE, dC))))
cat(sprintf("  correlation, across all K = 8 allocations, of the baseline tilt with the standardized Euler metric %s and with the composite %s\n",
  f4(cor(vapply(allk8, function(j) tilt(C$A_ds[, j]), 0), C$rf$d_euler[allk8])), f4(cor(vapply(allk8, function(j) tilt(C$A_ds[, j]), 0), C$full_comp[allk8]))))

# ---- 4. Consequences for the ranges quoted across the nine pools. The arm-label artifact is additive: with no effect, the
# noise-free bias as drawn equals (minus) the change made by a fair coin flip with the effect (section 1). So each pool's
# simulated bias at c = 0.35 is corrected by subtracting its noise-free bias with no effect (exact, adds no Monte Carlo noise).
cat("\n== 4. Unadjusted cluster ANCOVA bias at c = 0.35, effect log 0.5, as simulated and with the arm-label artifact removed\n")
art <- setNames(res$nf_null_drawn, res$pool)
eff <- do.call(rbind, lapply(names(files), function(s) { d <- do.call(rbind, lapply(files[[s]], rd))
  d0 <- d[d$estimator == "naive" & abs(d$delta - log(0.5)) < 1e-3 & abs(d$c) < 1e-9, ]; d35 <- d[d$estimator == "naive" & abs(d$delta - log(0.5)) < 1e-3 & abs(d$c - 0.35) < 1e-9, ]
  z35 <- d[d$estimator == "corezone" & abs(d$delta) < 1e-9 & abs(d$c - 0.35) < 1e-9, ]
  do.call(rbind, lapply(names(C$pools), function(pn) { a0 <- d0[d0$pool == pn, ]; a35 <- d35[d35$pool == pn, ]; zz <- z35[z35$pool == pn, ]
    data.frame(structure = s, pool = pn, b0 = a0$bias_anc, v0 = a0$rmse_anc^2 - a0$bias_anc^2, b35 = a35$bias_anc, b35_corrected = a35$bias_anc - art[[pn]],
               corezone_null_c35 = zz$bias_anc) })) }))
print(cbind(eff[1:2], as.data.frame(lapply(eff[c("b35", "b35_corrected", "corezone_null_c35")], f4))), row.names = FALSE)
for (s in names(files)) { e <- eff[eff$structure == s, ]
  cat(sprintf("%-4s simulated %s to %s | corrected %s to %s | corrected, as share of the effect %.2f%% to %.2f%%\n", s, f4(min(e$b35)), f4(max(e$b35)),
    f4(min(e$b35_corrected)), f4(max(e$b35_corrected)), 100 * min(e$b35_corrected) / abs(log(0.5)), 100 * max(e$b35_corrected) / abs(log(0.5)))) }
cat(sprintf("all structures: simulated %s to %s | corrected %s to %s (%.2f%% to %.2f%% of the effect)\n", f4(min(eff$b35)), f4(max(eff$b35)),
  f4(min(eff$b35_corrected)), f4(max(eff$b35_corrected)), 100 * min(eff$b35_corrected) / abs(log(0.5)), 100 * max(eff$b35_corrected) / abs(log(0.5))))
three <- eff[eff$pool %in% c("SR-cluster", "SR-K8", "FULL"), ]
cat(sprintf("three main cluster designs: simulated %s to %s | corrected %s to %s\n", f4(min(three$b35)), f4(max(three$b35)), f4(min(three$b35_corrected)), f4(max(three$b35_corrected))))

# crossover, as in step4/compare_step4.R section 5 (ANCOVA), with the corrected cluster bias at c = 0.35
cat("\n== 5. Crossover strength (as in compare_step4.R, section 5, ANCOVA) with the simulated and with the corrected cluster bias\n")
dep <- rd(file.path(P, "supporting/PROPOSED_icc_site_MAP.csv")); dep <- dep[abs(dep$icc - 0.05) < 1e-9, ]
site <- list(none = dep, k10 = rd("step2/out/step2_site_spatial_spatial_range10_nrep1000.csv"), k50 = rd("step2/out/step2_site_spatial_spatial_range50_nrep1000.csv"))
for (s in names(files)) for (sd_ in c("SR", "CRR")) { x <- site[[s]][site[[s]]$design == sd_ & site[[s]]$estimator == "naive" & abs(site[[s]]$delta - log(0.5)) < 1e-3, ]
  bs <- x$bias_lm[abs(x$c - 0.35) < 1e-9]; z0 <- x[abs(x$c) < 1e-9, ]; vs <- z0$rmse_lm^2 - z0$bias_lm^2; stopifnot(length(bs) == 1, nrow(z0) == 1)
  e <- eff[eff$structure == s, ]
  cx <- function(b35v) mapply(function(b0, b35, vc) { f <- function(zz) (bs * zz / 0.35)^2 + vs - (b0 + (b35 - b0) * zz / 0.35)^2 - vc
    if (f(0) < 0 && f(0.7) > 0) uniroot(f, c(0, 0.7))$root else if (f(0) >= 0) 0 else NA }, e$b0, b35v, e$v0)
  o1 <- cx(e$b35); o2 <- cx(e$b35_corrected); names(o1) <- names(o2) <- e$pool
  cat(sprintf("%-4s sites %-3s: simulated %.2f to %.2f (FULL %.2f, CORE %.2f) | corrected %.2f to %.2f (FULL %.2f, CORE %.2f)\n", s, sd_,
    min(o1), max(o1), o1["FULL"], o1["CORE"], min(o2), max(o2), o2["FULL"], o2["CORE"])) }

# ---- 6. RMSE and power claims of Results with the artifact taken into account. RMSE: variance from the simulated cell, bias
# corrected as above (approximate: the variance is the simulated one). Power cannot be corrected this way, so the power gaps
# are also given without the two pools whose noise-free bias with no effect exceeds 0.01 in size (FULL and CORE).
cat("\n== 6. RMSE with the corrected bias, and power gaps without the tilted pools (c = 0.35, effect log 0.5)\n")
tilted <- res$pool[abs(res$nf_null_drawn) > 0.01]; cat("tilted pools (|noise-free bias with no effect| > 0.01):", paste(tilted, collapse = ", "), "\n")
for (s in names(files)) { d <- do.call(rbind, lapply(files[[s]], rd))
  d35 <- d[d$estimator == "naive" & abs(d$delta - log(0.5)) < 1e-3 & abs(d$c - 0.35) < 1e-9, ]; d35 <- d35[match(names(C$pools), d35$pool), ]
  rm_c <- sqrt(d35$rmse_anc^2 - d35$bias_anc^2 + (d35$bias_anc - art[d35$pool])^2)
  x <- site[[s]][site[[s]]$design == "CRR" & site[[s]]$estimator == "naive" & abs(site[[s]]$delta - log(0.5)) < 1e-3 & abs(site[[s]]$c - 0.35) < 1e-9, ]
  sm <- site[[s]][abs(site[[s]]$delta - log(0.5)) < 1e-3 & abs(site[[s]]$c - 0.35) < 1e-9 & site[[s]]$design %in% c("SR", "CR", "CRR"), ]
  keep7 <- !(d35$pool %in% tilted)
  cat(sprintf("%-4s largest cluster RMSE: simulated %s (%s), corrected %s (%s); smallest site RMSE %s | power gap to the two-criterion site row: nine pools %s to %s, seven untilted %s to %s\n", s,
    f4(max(d35$rmse_anc)), d35$pool[which.max(d35$rmse_anc)], f4(max(rm_c)), d35$pool[which.max(rm_c)], f4(min(sm$rmse_lm)),
    f4(x$reject_lm - max(d35$reject_anc)), f4(x$reject_lm - min(d35$reject_anc)), f4(x$reject_lm - max(d35$reject_anc[keep7])), f4(x$reject_lm - min(d35$reject_anc[keep7])))) }
