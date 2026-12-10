#!/usr/bin/env Rscript
# 2026-12-02. Additional file 4: robustness. Writes the rows of Tables 4.1 to 4.10 (out/af4_table_4_*.tex) and the numbers
# quoted in its text, from the deposited result files, the mass-check outputs, and out/af4_tilt_by_pool.csv (written by
# af4_tilt.R, whose claims and verdicts are in CLAIMS_TO_TEST_af4_before_run.txt and RESULTS_af4_tilt_verdicts.txt).
# No simulation. Run from the reframe folder with PKG set to the package root, after af4_tilt.R.
options(width = 200); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P)); SUP <- file.path(P, "supporting")
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
rs <- function(f) rd(file.path(SUP, f))
f3 <- function(x) ifelse(round(x * 1e4) %% 10 == 5, sprintf("%.4f", x), sprintf("%.3f", x))
sg <- function(x) { v <- f3(x); v <- sub("^-(0\\.0+)$", "\\1", v); sub("^-", "$-$", v) }
rng <- function(x) paste(sg(min(x)), "to", sg(max(x)))
wr <- function(k, rows) { f <- sprintf("additional_files_numbers/out/af4_table_4_%s.tex", k)
  writeLines(c(sprintf("%% Written by additional_files_numbers/af4_numbers.R. Do not edit by hand."), rows), f); cat(sprintf("wrote %s (%d rows)\n", f, length(rows))) }
row <- function(...) paste0(paste(c(...), collapse = " & "), "\\\\")
TL <- rd("additional_files_numbers/out/af4_tilt_by_pool.csv")
tl <- function(run, design, analysis, c = 0.35, kernel = NULL, keep = 0.70) {
  d <- TL[TL$run == run & TL$design == design & TL$analysis == analysis & abs(TL$c - c) < 1e-9 & abs(TL$keep - keep) < 1e-9, ]
  if (!is.null(kernel)) d <- d[d$kernel == kernel, ]
  if (nrow(d) > 1 && max(abs(diff(d$nf_null))) < 1e-12) d <- d[1, ]   # the kernel run and the 30% censoring run share one pool
  stopifnot(nrow(d) == 1); d }
ANA <- c(naive = "Unadjusted", corezone = "Most exposed excluded", adjusted = "Adjusted for exposure")
mcse_p <- function(p, n) sqrt(p * (1 - p) / n)

# ---- Table 4.1: malaria site designs at c = 0.35 (deposited Tables 1 and 3, the CC run) ----
cat("== Table 4.1: malaria site designs, c = 0.35, sigma = 0, binomial analysis\n")
oc <- rs("PROPOSED_oc_results_MAP.csv"); occ <- rs("PROPOSED_cc_baseline_MAP_oc.csv"); occ$design <- "CC"; o1 <- rbind(oc, occ[, names(oc)])
D1 <- c(SR = "Simple randomization", CR = "Balance", CRR = "Balance and low exposure", CC = "Low cross-arm flux only")
r1 <- c(); for (a in names(ANA)) { first <- TRUE; for (d in names(D1)) { x <- o1[o1$design == d & o1$estimator == a, ]; t <- tl("malaria main", d, a)
  r1 <- c(r1, row(if (first) ANA[[a]] else "", D1[[d]], sg(x$bias), sg(x$bias - t$nf_null), f3(x$rmse), f3(x$cover), f3(x$typeI), f3(x$power))); first <- FALSE }
  if (a != "adjusted") r1 <- c(r1, "\\addlinespace") }
wr("1", r1)

# ---- Table 4.2: contamination strength 0 to 0.7, unadjusted, SR and CRR (deposited Table 2) ----
ocs <- rs("PROPOSED_oc_sensitivity_MAP.csv"); r2 <- c()
for (i in seq_len(nrow(ocs))) { cc <- ocs$c[i]
  n0 <- function(d) if (cc == 0) 0 else tl("malaria main", d, "naive", c = cc)$nf_null
  r2 <- c(r2, row(sprintf("%.2f", cc), sg(ocs$bias_SR[i]), sg(ocs$bias_SR[i] - n0("SR")), sg(ocs$bias_CRR[i]), sg(ocs$bias_CRR[i] - n0("CRR")),
                  f3(ocs$cov_SR[i]), f3(ocs$cov_CRR[i]))) }
wr("2", r2)

# ---- Table 4.3: cluster pools, sigma = 0, binomial analysis, c = 0 to 0.5 (deposited Table 16) ----
doc <- rs("PROPOSED_objectives_oc_MAP.csv")
PL <- c("SR-cluster" = "Uniform, all 331", "CR-cluster" = "Top 40, balance", "CC-cluster" = "Top 40, leakage", "TRIM" = "Top 40, both",
        "CORE" = "Composite, no topology", "FULL" = "Composite")
r3 <- c(); for (cc in sort(unique(doc$c))) { r3 <- c(r3, sprintf("\\multicolumn{12}{l}{\\emph{$c=%s$}}\\\\", format(cc)))
  for (p in names(PL)) { g <- function(a) doc[doc$pool == p & doc$estimator == a & abs(doc$c - cc) < 1e-9, ]
    n0 <- function(a) if (cc == 0) 0 else tl("clusters", p, a, c = cc)$nf_null
    na <- g("naive"); co <- g("corezone"); ad <- g("adjusted")
    r3 <- c(r3, row(PL[[p]], sg(na$bias), sg(na$bias - n0("naive")), f3(na$cover), f3(na$typeI),
                    sg(co$bias), sg(co$bias - n0("corezone")), f3(co$cover), f3(co$typeI), f3(ad$rmse), f3(ad$cover), f3(ad$typeI))) } }
wr("3", r3)
cat(sprintf("Table 4.3 text: at c = 0, coverage %s, rejection %s over the six pools and three analyses\n",
            rng(doc$cover[doc$c == 0]), rng(doc$typeI[doc$c == 0])))
for (cc in c(0.2, 0.35, 0.5)) { x <- doc[abs(doc$c - cc) < 1e-9 & doc$estimator == "naive", ]
  cr <- sapply(x$pool, function(p) x$bias[x$pool == p] - tl("clusters", p, "naive", c = cc)$nf_null)
  cat(sprintf("  c = %.2f unadjusted: composite %s (%s simulated); uniform %s (%s); lowest corrected: %s %s\n", cc,
      sg(cr["FULL"]), sg(x$bias[x$pool == "FULL"]), sg(cr["SR-cluster"]), sg(x$bias[x$pool == "SR-cluster"]), names(which.min(cr)), sg(min(cr)))) }
cat(sprintf("  core-zone n (allocations estimable) per pool: %s\n", paste(sprintf("%s %d", TL$design[TL$run == "clusters" & TL$analysis == "corezone" & TL$c == 0.35],
            TL$allocations[TL$run == "clusters" & TL$analysis == "corezone" & TL$c == 0.35]), collapse = ", ")))

# ---- Table 4.4: the adjusted analysis on whole clusters with between-cluster variance (deposited Appendix D run) ----
ic <- rs("PROPOSED_icc_objectives_MAP.csv"); ia <- ic[ic$estimator == "adjusted", ]
stopifnot(all(ia$n_cl == 0), length(unique(ia$pool)) == 9)
r4 <- c(); for (icc in sort(unique(ia$icc))) for (cc in sort(unique(ia$c))) {
  e <- ia[abs(ia$icc - icc) < 1e-9 & abs(ia$c - cc) < 1e-9 & ia$delta != 0, ]; z <- ia[abs(ia$icc - icc) < 1e-9 & abs(ia$c - cc) < 1e-9 & ia$delta == 0, ]
  stopifnot(nrow(e) == 9, nrow(z) == 9)
  r4 <- c(r4, row(sprintf("%.2f", icc), sprintf("%.2f", cc), rng(e$rmse), rng(e$cover_binom), rng(z$reject_binom), rng(e$rmse_glmm), rng(e$cover_glmm), rng(z$reject_glmm))) }
wr("4", r4)
cat(sprintf("Table 4.4 text: replicates per cell %d to %d (GLMM %d to %d); ICC > 0: binomial coverage %s, GLMM coverage %s\n", min(ia$n_binom), max(ia$n_binom), min(ia$n_glmm), max(ia$n_glmm),
            rng(ia$cover_binom[ia$icc > 0 & ia$delta != 0]), rng(ia$cover_glmm[ia$icc > 0 & ia$delta != 0])))

# ---- Table 4.5: kernel misspecification (deposited Table 12) ----
dk <- rs("PROPOSED_sensitivity_kernel_MAP.csv"); D5 <- c(SR = "Simple", CR = "Balance", CRR = "Balance, low exposure")
KN <- c("gravity d^-2 (as designed)" = "$d^{-2}$ (assumed)", "gravity d^-1" = "$d^{-1}$", "gravity d^-3" = "$d^{-3}$", "exponential exp(-d/10 km)" = "$e^{-d/10\\,\\mathrm{km}}$")
r5 <- c(); for (k in names(KN)) { first <- TRUE; for (d in names(D5)) { g <- function(a) dk[dk$kernel == k & dk$design == d & dk$estimator == a, ]
    t <- function(a) tl("malaria sensitivity", d, a, kernel = k)$nf_null
    r5 <- c(r5, row(if (first) KN[[k]] else "", D5[[d]], sg(g("naive")$bias), sg(g("naive")$bias - t("naive")), f3(g("naive")$cover),
                    sg(g("corezone")$bias), sg(g("corezone")$bias - t("corezone")), f3(g("corezone")$cover),
                    sg(g("adjusted")$bias), sg(g("adjusted")$bias - t("adjusted")), f3(g("adjusted")$rmse), f3(g("adjusted")$cover))); first <- FALSE }
  if (k != names(KN)[4]) r5 <- c(r5, "\\addlinespace") }
wr("5", r5)
wk <- dk[dk$kernel != "gravity d^-2 (as designed)", ]
for (d in names(D5)) { x <- wk[wk$design == d & wk$estimator == "naive", ]; cr <- x$bias - sapply(x$kernel, function(k) tl("malaria sensitivity", d, "naive", kernel = k)$nf_null)
  cat(sprintf("Table 4.5 text: %s unadjusted bias over the three wrong kernels: simulated %s, tilt removed %s\n", d, rng(x$bias), rng(cr))) }
cat(sprintf("  adjusted coverage: d^-1 %s, d^-3 %s, exponential %s, assumed %s\n", rng(dk$cover[dk$kernel == "gravity d^-1" & dk$estimator == "adjusted"]),
  rng(dk$cover[dk$kernel == "gravity d^-3" & dk$estimator == "adjusted"]), rng(dk$cover[grepl("exponential", dk$kernel) & dk$estimator == "adjusted"]),
  rng(dk$cover[grepl("as designed", dk$kernel) & dk$estimator == "adjusted"])))

# ---- Table 4.6: censoring fraction and pool size (deposited Table 13) ----
dce <- rs("PROPOSED_sensitivity_censoring_MAP.csv"); r6a <- c()
for (fr in sort(unique(dce$dropped_fraction))) { cells <- c(); for (d in c("SR", "CR", "CRR")) { x <- dce[abs(dce$dropped_fraction - fr) < 1e-9 & dce$design == d, ]
    t <- tl("malaria sensitivity", d, "corezone", keep = 1 - fr, kernel = "gravity d^-2 (as designed)")
    cells <- c(cells, sg(x$bias), sg(x$bias - t$nf_null), f3(x$cover)) }
  r6a <- c(r6a, row(sprintf("%.0f\\%%", 100 * fr), cells)) }
wr("6a", r6a)
dp <- rs("PROPOSED_sensitivity_poolsize_MAP.csv"); r6b <- c()
for (k in sort(unique(dp$pool_size))) { g <- function(a) dp[dp$pool_size == k & dp$estimator == a, ]; t <- function(a) tl("malaria sensitivity", paste0("CRR top ", k), a)$nf_null
  r6b <- c(r6b, row(k, sprintf("%.0f", g("naive")$mean_leakage / 1e3), f3(g("naive")$mean_imbalance), sg(g("naive")$bias), sg(g("naive")$bias - t("naive")), f3(g("naive")$cover),
                    sg(g("corezone")$bias), sg(g("corezone")$bias - t("corezone")), f3(g("corezone")$cover), f3(g("adjusted")$rmse), f3(g("adjusted")$cover))) }
wr("6b", r6b)

# ---- Table 4.7: eight candidate spaces (deposited Table 14) ----
dsd <- rs("PROPOSED_pool_seed_stability_MAP.csv")
dsd$corr <- dsd$bias - mapply(function(s, d, a) TL$nf_null[TL$run == "malaria seeds" & TL$kernel == as.character(s) & TL$design == d & TL$analysis == a], dsd$seed, dsd$design, dsd$estimator)
r7 <- c(); for (d in c("SR", "CRR")) {   # each design as a heading row (2026-12-02, so that its name is not broken across lines)
  r7 <- c(r7, sprintf("\\multicolumn{12}{l}{\\emph{%s}}\\\\", c(SR = "Simple randomization", CRR = "Balance and low exposure")[[d]]))
  for (a in names(ANA)) { x <- dsd[dsd$design == d & dsd$estimator == a, ]; stopifnot(nrow(x) == 8)
  r7 <- c(r7, row(ANA[[a]],
                  sg(min(x$bias)), sg(mean(x$bias)), sg(max(x$bias)), sg(min(x$corr)), sg(mean(x$corr)), sg(max(x$corr)),
                  f3(min(x$cover)), f3(mean(x$cover)), f3(max(x$cover)), f3(mean(x$rmse)), f3(mean(x$typeI)))) } }
wr("7", r7)
x <- dsd[dsd$design == "CRR" & dsd$estimator == "corezone", ]; cat(sprintf("Table 4.7 text: CRR most exposed excluded, tilt removed, by seed: %s\n", paste(sprintf("%d %s", x$seed, f3(x$corr)), collapse = ", ")))

# ---- Tables 4.8 and 4.9: Yemen and Louisiana (deposited Tables 7 to 11, the CC runs, and the c = 0 runs) ----
geo_rows <- function(run, ocf, ccf, D) { o <- rbind(rs(ocf), { x <- rs(ccf); x$design <- "CC"; x[, names(rs(ocf))] }); r <- c()
  for (a in names(ANA)) { first <- TRUE; for (d in names(D)) { x <- o[o$design == d & o$estimator == a, ]; t <- tl(run, d, a)
      r <- c(r, row(if (first) ANA[[a]] else "", D[[d]], sg(x$bias), sg(x$bias - t$nf_null), f3(x$rmse), f3(x$cover), f3(x$typeI), f3(x$power))); first <- FALSE }
    if (a != "adjusted") r <- c(r, "\\addlinespace") }; r }
wr("8", geo_rows("Yemen", "PROPOSED_third_trial_oc.csv", "PROPOSED_cc_baseline_cholera_oc.csv", D1))
D9 <- c(SR = "Simple randomization", CR = "Balance", CRR_sym = "Balance and low total flux", CRR_dir = "Balance and low net flux", CC = "Low total flux only")
wr("9", geo_rows("Louisiana", "PROPOSED_covid_directional_oc.csv", "PROPOSED_cc_baseline_covid_oc.csv", D9))
sy <- rs("PROPOSED_third_trial_sweep.csv"); sl <- rs("PROPOSED_covid_directional_sweep.csv")
wr("8b", vapply(c("SR", "CR", "CRR"), function(d) row(D1[[d]], f3(sy[[d]])), ""))
wr("9b", vapply(c("SR", "CR", "CRR_sym", "CRR_dir"), function(d) row(D9[[d]], f3(sl[[d]])), ""))
dld <- rs("PROPOSED_covid_directional_diagnostics.csv"); dlc <- rs("PROPOSED_cc_baseline_covid_diagnostics.csv")
y0 <- rs("PROPOSED_third_trial_oc_c0.csv"); l0 <- rs("PROPOSED_covid_directional_oc_c0.csv")
cat(sprintf("Yemen c = 0: coverage %s, rejection with no effect %s, unadjusted and core-zone bias %s\n", rng(y0$cover), rng(y0$typeI), rng(y0$bias[y0$estimator != "adjusted"])))
cat(sprintf("Louisiana c = 0: coverage %s, rejection with no effect %s, unadjusted and core-zone bias %s\n", rng(l0$cover), rng(l0$typeI), rng(l0$bias[l0$estimator != "adjusted"])))
cat("Louisiana diagnostics (net-flux imbalance, total flux, covariate imbalance):\n"); print(dld); print(dlc)
dy <- rs("PROPOSED_third_trial_diagnostics.csv"); dyc <- rs("PROPOSED_cc_baseline_cholera_diagnostics.csv"); cat("Yemen diagnostics:\n"); print(dy); print(dyc)
for (rn in c("Yemen", "Louisiana")) { x <- TL[TL$run == rn & TL$analysis != "adjusted", ]
  cat(sprintf("%s: largest |noise-free - simulated| %s; corrected unadjusted bias: %s\n", rn, f3(max(abs(x$diff_stand_in))),
      paste(sprintf("%s %s", x$design[x$analysis == "naive"], f3(x$sim_corrected[x$analysis == "naive"])), collapse = ", "))) }

# ---- Table 4.10: the gravity mass (mass_check_ancova and armswap_check outputs) ----
R0 <- file.path(P, "reframe_runs")
m2 <- rd(file.path(R0, "mass_check_ancova/out/part2_mass_versions.csv")); fc <- rd(file.path(R0, "armswap_check/out/mass_versions_fair_coin.csv"))
sc <- rd(file.path(R0, "armswap_check/out/mass_versions_site_corrected.csv"))
stopifnot(identical(m2$version, fc$version), identical(m2$version, sc$version), nrow(m2) == 22)
M <- data.frame(version = m2$version, SR = sc$SR_c, CRR = sc$CRR_c, ts_all = m2$clusters_all, ts_K8 = m2$clusters_K8, ts_FULL = m2$clusters_FULL,
                an_all = fc$anc_clusters_all_drawn, an_K8 = fc$anc_clusters_K8_drawn, an_FULL = fc$anc_clusters_FULL_drawn,
                fa_all = fc$anc_clusters_all_fair, fa_K8 = fc$anc_clusters_K8_fair, fa_FULL = fc$anc_clusters_FULL_fair)
stopifnot(max(abs(M$an_all - m2$anc_clusters_all)) < 1e-12)
sh <- grepl("^shuffle", M$version); cols <- names(M)[-1]
r10 <- c(row("Examined counts", f3(unlist(M[M$version == "examined_counts", cols]))), row("Equal masses", f3(unlist(M[M$version == "equal_masses", cols]))))
r10 <- c(r10, row("20 shuffles, smallest", f3(sapply(M[sh, cols], min))), row("20 shuffles, mean", f3(sapply(M[sh, cols], mean))), row("20 shuffles, largest", f3(sapply(M[sh, cols], max))))
wr("10", r10)
gap <- M$CRR - pmax(M$fa_all, M$fa_K8, M$fa_FULL)
cat(sprintf("Table 4.10 text: over the 22 versions, SR %s, CRR %s, fair-coin cluster rows %s; smallest gap CRR minus largest fair-coin cluster row %s (%s)\n",
            rng(M$SR), rng(M$CRR), rng(unlist(M[, c("fa_all", "fa_K8", "fa_FULL")])), f3(min(gap)), M$version[which.min(gap)]))
cat(sprintf("  two-stage minus ANCOVA (as drawn), all rows: %s\n", rng(unlist(M[, c("ts_all", "ts_K8", "ts_FULL")]) - unlist(M[, c("an_all", "an_K8", "an_FULL")]))))

# ---- the tilt run, summarized for the text ----
ua <- TL$analysis != "adjusted"
cat(sprintf("\nTilt run: rows %d; largest |noise-free - simulated| (unadjusted, core-zone) %s, at c <= 0.5 %s; adjusted under the assumed kernel, largest |noise-free bias| %.1e\n",
    nrow(TL), f3(max(abs(TL$diff_stand_in[ua]))), f3(max(abs(TL$diff_stand_in[ua & TL$c <= 0.5]))),
    max(abs(TL$nf_eff[TL$analysis == "adjusted" & !grepl("d\\^-1|d\\^-3|exponential", TL$kernel)]))))
cat(sprintf("  subtraction minus fair coin: unadjusted and core-zone %s, all rows %s\n", f3(max(abs(TL$sub_minus_fair[ua]))), f3(max(abs(TL$sub_minus_fair)))))
cat(sprintf("  site pools, unadjusted at c = 0.35, noise-free bias with no effect: %s\n",
    paste(sprintf("%s %s %s", TL$run, TL$design, sg(TL$nf_null))[TL$analysis == "naive" & TL$c == 0.35 & TL$run %in% c("malaria main", "Yemen", "Louisiana")], collapse = "; ")))
cat(sprintf("  exponential kernel, adjusted, balance and low exposure: noise-free bias with no effect %s\n", sg(tl("malaria sensitivity", "CRR", "adjusted", kernel = "exponential exp(-d/10 km)")$nf_null)))

# ---- Monte Carlo standard errors (added 2026-12-02 after the first run, for the text and the captions) ----
# The SD of the estimate is taken from the deposited RMSE and bias, sqrt(RMSE^2 - bias^2), so these are approximate
# (both are rounded to three decimals). The MCSE of a difference treats the two cells as independent (separate draws).
cat("\nMonte Carlo standard errors (SD from the rounded RMSE and bias)\n")
sdb <- function(x) sqrt(pmax(x$rmse^2 - x$bias^2, 0))
f4 <- function(x) sprintf("%.4f", x)
mx <- function(lab, x, n) { u <- x$estimator != "adjusted"
  cat(sprintf("  %s (n = %d): largest MCSE of bias, unadjusted and most exposed excluded %s, adjusted %s; largest MCSE of coverage %s\n",
              lab, n, f4(max(sdb(x[u, ]) / sqrt(n))), if (any(!u)) f4(max(sdb(x[!u, ]) / sqrt(n))) else "none", f4(max(sqrt(x$cover * (1 - x$cover) / n))))) }
ly <- rbind(rs("PROPOSED_third_trial_oc.csv"), rs("PROPOSED_cc_baseline_cholera_oc.csv")[, names(rs("PROPOSED_third_trial_oc.csv"))])
ll <- rbind(rs("PROPOSED_covid_directional_oc.csv"), rs("PROPOSED_cc_baseline_covid_oc.csv")[, names(rs("PROPOSED_covid_directional_oc.csv"))])
mx("Table 4.1, malaria site designs", o1, 1000); mx("Table 4.3, cluster pools", doc[doc$c > 0, ], 1500); mx("Table 4.5, kernels", dk, 1000)
mx("Table 4.6a, censoring", dce, 1000); mx("Table 4.6b, pool size", dp, 1000); mx("Table 4.7, seeds", dsd, 1000)
mx("Table 4.8, Yemen", ly, 1000); mx("Table 4.9, Louisiana", ll, 2500)
cat("Differences quoted in the text (tilt removed; MCSE of the simulated difference, which the tilt removal does not change):\n")
md <- function(lab, x1, x2, n, run, d1, d2, a, c = 0.35, kernel = NULL) {
  b1 <- x1$bias - tl(run, d1, a, c = c, kernel = kernel)$nf_null; b2 <- x2$bias - tl(run, d2, a, c = c, kernel = kernel)$nf_null
  se <- sqrt(sdb(x1)^2 / n + sdb(x2)^2 / n)
  cat(sprintf("  %s: %s against %s, difference %s, MCSE %s, %.1f MCSEs\n", lab, f3(b1), f3(b2), f3(b1 - b2), f4(se), abs(b1 - b2) / se)) }
g1 <- function(o, d, a) { x <- o[o$design == d & o$estimator == a, ]; stopifnot(nrow(x) == 1); x }
md("malaria, unadjusted, low exposure only minus balance and low exposure", g1(o1, "CC", "naive"), g1(o1, "CRR", "naive"), 1000, "malaria main", "CC", "CRR", "naive")
md("Yemen, unadjusted, balance and low exposure minus simple randomization", g1(ly, "CRR", "naive"), g1(ly, "SR", "naive"), 1000, "Yemen", "CRR", "SR", "naive")
md("Louisiana, unadjusted, balance and low total flux minus simple randomization", g1(ll, "CRR_sym", "naive"), g1(ll, "SR", "naive"), 2500, "Louisiana", "CRR_sym", "SR", "naive")
md("Louisiana, unadjusted, low net flux minus low total flux", g1(ll, "CRR_dir", "naive"), g1(ll, "CRR_sym", "naive"), 2500, "Louisiana", "CRR_dir", "CRR_sym", "naive")
md("Louisiana, most exposed excluded, low net flux minus low total flux", g1(ll, "CRR_dir", "corezone"), g1(ll, "CRR_sym", "corezone"), 2500, "Louisiana", "CRR_dir", "CRR_sym", "corezone")
gc <- function(p, a) { x <- doc[doc$pool == p & doc$estimator == a & abs(doc$c - 0.35) < 1e-9, ]; stopifnot(nrow(x) == 1); x }
md("clusters c = 0.35, unadjusted, composite minus uniform", gc("FULL", "naive"), gc("SR-cluster", "naive"), 1500, "clusters", "FULL", "SR-cluster", "naive")
md("clusters c = 0.35, unadjusted, leakage only minus composite", gc("CC-cluster", "naive"), gc("FULL", "naive"), 1500, "clusters", "CC-cluster", "FULL", "naive")
gk <- function(k, d) { x <- dk[dk$kernel == k & dk$design == d & dk$estimator == "naive", ]; stopifnot(nrow(x) == 1); x }
ek <- "exponential exp(-d/10 km)"
md("exponential kernel, unadjusted, balance minus simple randomization", gk(ek, "CR"), gk(ek, "SR"), 1000, "malaria sensitivity", "CR", "SR", "naive", kernel = ek)
