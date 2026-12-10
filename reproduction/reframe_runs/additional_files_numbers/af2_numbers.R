#!/usr/bin/env Rscript
# 2026-12-02. Numbers for Additional file 2 (the two-stage cluster analysis beside cluster analysis of covariance).
# Section 1 tests the claims in additional_files_numbers/CLAIMS_TO_TEST_af2_before_run.txt on noise-free logits (no
# simulation). Sections 2 to 5 read the step 4 and check3 result files and write the LaTeX rows of Tables 2.1 to 2.5 of
# Additional file 2 into additional_files_numbers/out/ (no table number is typed by hand). Run from the reframe folder
# (the folder that holds step2/, step4/, and check3/) with PKG set to the package root. Nothing is simulated.
options(width = 220); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = tempdir())
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
src <- function(file, lines) { e <- new.env(); eval(parse(text = readLines(file)[lines]), e); e }
f3 <- function(x) ifelse(round(x * 1e4) %% 10 == 5, sprintf("%.4f", x), sprintf("%.3f", x))
sg <- function(x) { v <- f3(x); v <- sub("^-(0\\.000)$", "\\1", v); sub("^-", "$-$", v) }
rg <- function(x) if (f3(min(x)) == f3(max(x))) sg(min(x)) else paste(sg(min(x)), "to", sg(max(x)))
alt <- function(x) abs(x - log(0.5)) < 1e-3; nul <- function(x) abs(x) < 1e-9
dir.create("additional_files_numbers/out", showWarnings = FALSE)
hd <- "% Written by additional_files_numbers/af2_numbers.R. Do not edit by hand."

# ---- 1. Noise-free two-stage and ANCOVA at c = 0 (claims file), by pool, with the pool weights of armswap_check.R ----
C <- src("step2/icc_objectives_step2.R", 19:83); L0 <- qlogis(C$v$p0); st <- factor(C$v$strat); delta <- log(0.5)
two_nf <- function(a, cl) { el <- L0 + delta * a; r <- residuals(lm(el ~ st + L0))
  rc <- tapply(r, cl, mean); ac <- tapply(a, cl, function(x) x[1]); mean(rc[ac == 1]) - mean(rc[ac == 0]) }
D_of <- function(a, cl) { pa <- fitted(lm(a ~ st + L0)); pc <- tapply(pa, cl, mean); ac <- tapply(a, cl, function(x) x[1]); mean(pc[ac == 1]) - mean(pc[ac == 0]) }
anc_nf <- function(a, cl) { el <- L0 + delta * a
  cd <- data.frame(el = tapply(el, cl, mean), arm = tapply(a, cl, function(x) x[1]), p0 = tapply(L0, cl, mean), strat = factor(tapply(as.integer(st), cl, function(x) x[1])))
  unname(coef(lm(el ~ arm + strat + p0, data = cd))["arm"]) }
sim0 <- rd("step4/out/step4_cluster_site_c0_rangenone_nrep1500.csv"); sim0 <- sim0[sim0$estimator == "naive" & alt(sim0$delta) & abs(sim0$c) < 1e-9, ]
cat("== 1. Noise-free two-stage and cluster ANCOVA with the effect log 0.5 and no contamination, by pool\n")
nf <- do.call(rbind, lapply(names(C$pools), function(pn) { idx <- C$pools[[pn]]
  w <- if (pn == "SR-FULLmix") { mx <- C$mix; pt <- C$part; (as.numeric(mx[pt[idx]]) / sum(mx)) / as.numeric(table(pt[idx])[pt[idx]]) } else rep(1 / length(idx), length(idx))
  tw <- vapply(idx, function(j) two_nf(C$A_ds[, j], C$CL[, j]), 0); D <- vapply(idx, function(j) D_of(C$A_ds[, j], C$CL[, j]), 0)
  an <- vapply(idx, function(j) anc_nf(C$A_ds[, j], C$CL[, j]), 0); x <- sim0[sim0$pool == pn, ]; stopifnot(nrow(x) == 1)
  data.frame(pool = pn, identity_gap = max(abs(tw - delta * (1 - D))), mean_D = sum(w * D), share_D_positive = sum(w * (D > 0)),
    nf_bias_two = sum(w * tw) - delta, sim_bias_two = x$bias_cl, mcse_two = sqrt(x$n_cl / (x$n_cl - 1)) * sqrt(max(x$rmse_cl^2 - x$bias_cl^2, 0)) / sqrt(x$n_cl),
    nf_bias_anc = max(abs(an - delta)), sim_bias_anc = x$bias_anc) }))
nf$sim_minus_nf <- nf$sim_bias_two - nf$nf_bias_two
print(data.frame(pool = nf$pool, identity_gap = sprintf("%.1e", nf$identity_gap), mean_D = sprintf("%.4f", nf$mean_D), share_D_pos = sprintf("%.3f", nf$share_D_positive),
  nf_bias_two = sprintf("%.4f", nf$nf_bias_two), sim_bias_two = sprintf("%.4f", nf$sim_bias_two), sim_minus_nf = sprintf("%.4f", nf$sim_minus_nf),
  z = sprintf("%.2f", nf$sim_minus_nf / nf$mcse_two), anc_nf_max_abs = sprintf("%.1e", nf$nf_bias_anc), sim_bias_anc = sprintf("%.4f", nf$sim_bias_anc)), row.names = FALSE)
cat(sprintf("prediction 1 (identity to 1e-10): %s; prediction 2 (mean D > 0 and bias 0.010 to 0.035 in every pool): %s; prediction 3 (|simulated - noise-free| < 0.010): %s, largest %.4f; prediction 4 (ANCOVA exact): %s\n",
  all(nf$identity_gap < 1e-10), all(nf$mean_D > 0 & nf$nf_bias_two > 0.010 & nf$nf_bias_two < 0.035), all(abs(nf$sim_minus_nf) < 0.010), max(abs(nf$sim_minus_nf)), all(nf$nf_bias_anc < 1e-10)))
cat(sprintf("noise-free two-stage bias over the nine pools: %s to %s; simulated: %s to %s\n", sprintf("%.4f", min(nf$nf_bias_two)), sprintf("%.4f", max(nf$nf_bias_two)),
  sprintf("%.4f", min(nf$sim_bias_two)), sprintf("%.4f", max(nf$sim_bias_two))))
write.csv(nf, "additional_files_numbers/out/af2_noisefree_two_stage.csv", row.names = FALSE)

# ---- 2. Table 2.1: the three main cluster designs at c = 0.35, effect log 0.5, unadjusted, both analyses ----
cl <- list(none = rbind(rd("step4/out/step4_cluster_site_c0_rangenone_nrep1500.csv"), rd("step4/out/step4_cluster_site_ladder_rangenone_nrep1500.csv")),
           k10 = rd("step4/out/step4_cluster_spatial_spatial_range10_nrep1500.csv"), k50 = rd("step4/out/step4_cluster_spatial_spatial_range50_nrep1500.csv"))
for (s in names(cl)) stopifnot(length(unique(cl[[s]]$pool)) == 9)
sel <- function(x, est, d, cc) x[x$estimator == est & (if (d == "null") nul(x$delta) else alt(x$delta)) & abs(x$c - cc) < 1e-9, ]
slab <- c(none = "Independent", k10 = "Shared at 10~km", k50 = "Shared at 50~km")
dlab <- c("SR-cluster" = "All three resolutions", "SR-K8" = "$K=8$", FULL = "Top 40 of the composite")
t21 <- unlist(lapply(names(cl), function(s) { x <- sel(cl[[s]], "naive", "alt", 0.35)
  c(paste0("\\multicolumn{9}{@{}l}{\\emph{", slab[s], "}}\\\\"), vapply(names(dlab), function(pn) { r <- x[x$pool == pn, ]; stopifnot(nrow(r) == 1)
    paste0(dlab[pn], " & ", sg(r$bias_cl), " & ", sg(r$rmse_cl), " & ", sg(r$cover_cl), " & ", sg(r$reject_cl), " & ", sg(r$bias_anc), " & ", sg(r$rmse_anc), " & ", sg(r$cover_anc), " & ", sg(r$reject_anc), "\\\\") }, "")) }))
writeLines(c(hd, t21), "additional_files_numbers/out/af2_table_2_1.tex")

# ---- 3. Table 2.2: ranges over the nine pools, by measure, analysis, and variance structure ----
meas <- list(
  list("Type I error, unadjusted", "naive", "null", 0, "reject"),
  list("Type I error, most exposed excluded", "corezone", "null", 0, "reject"),
  list("Bias, $c=0$", "naive", "alt", 0, "bias"), list("Power, $c=0$", "naive", "alt", 0, "reject"),
  list("Bias, $c=0.35$", "naive", "alt", 0.35, "bias"), list("RMSE, $c=0.35$", "naive", "alt", 0.35, "rmse"),
  list("Coverage, $c=0.35$", "naive", "alt", 0.35, "cover"), list("Power, $c=0.35$", "naive", "alt", 0.35, "reject"),
  list("Bias, most exposed excluded, $c=0.35$", "corezone", "alt", 0.35, "bias"))
t22 <- unlist(lapply(meas, function(m) vapply(c(two = "_cl", anc = "_anc"), function(sfx) {
  cells <- vapply(names(cl), function(s) { x <- sel(cl[[s]], m[[2]], m[[3]], m[[4]]); stopifnot(nrow(x) == 9); rg(x[[paste0(m[[5]], sfx)]]) }, "")
  paste0(if (sfx == "_cl") m[[1]] else "", " & ", if (sfx == "_cl") "Two-stage" else "ANCOVA", " & ", paste(cells, collapse = " & "), "\\\\") }, "")))
writeLines(c(hd, t22), "additional_files_numbers/out/af2_table_2_2.tex")
cat("\n== 3. Table 2.2 rows (ranges over the nine pools; two-stage, then ANCOVA)\n"); cat(gsub("\\$|\\\\\\\\", "", t22), sep = "\n")

# ---- 4. Table 2.3: the panel, two-stage / ANCOVA ----
panel <- rd("step4/out/step4_cluster_site_panel_rangenone_nrep1500.csv")
plab <- c("P-CLARA-8" = "k-medoids, $K=8$", "P-Spectral-8" = "Spectral, $K=8$", "P-Kmeans-8" = "k-means, $K=8$", "P-Ward-8" = "Ward, $K=8$",
  "P-Kmeans-12" = "k-means, $K=12$", "P-Spectral-12" = "Spectral, $K=12$", "P-Kmeans-16" = "k-means, $K=16$", "P-Spectral-16" = "Spectral, $K=16$")
stopifnot(setequal(unique(panel$pool), names(plab)))
pv <- function(pn, est, d, cc, col) { r <- sel(panel, est, d, cc); r <- r[r$pool == pn, ]; stopifnot(nrow(r) == 1); paste0(sg(r[[paste0(col, "_cl")]]), " / ", sg(r[[paste0(col, "_anc")]])) }
t23 <- vapply(names(plab), function(pn) paste0(plab[pn], " & ", pv(pn, "naive", "alt", 0.35, "bias"), " & ", pv(pn, "naive", "alt", 0.35, "rmse"), " & ",
  pv(pn, "naive", "alt", 0.35, "cover"), " & ", pv(pn, "naive", "alt", 0.35, "reject"), " & ", pv(pn, "naive", "alt", 0, "reject"), " & ", pv(pn, "naive", "null", 0, "reject"), "\\\\"), "")
writeLines(c(hd, t23), "additional_files_numbers/out/af2_table_2_3.tex")

# ---- 5. Tables 2.4 and 2.5: six cluster analyses on the same simulated trials (check3/neon_df_check.csv, 4,000 replicates) ----
dfc <- rd("check3/neon_df_check.csv")
elab <- c(a_deposited_two_stage = "(a) Two-stage, as deposited: $t$ test, $K-2$ df", "e_deposited_on_K-4_df" = "(b) Two-stage estimate, $t$ test on $K-4$ df",
  b_Welch_on_residuals = "(c) Two-stage estimate, Welch $t$ test", c_stratified_on_residuals = "(d) Residual means on arm and stratum, $K-3$ df",
  "f_stratified_on_K-4_df" = "(e) Residual means on arm and stratum, $K-4$ df", d_cluster_ANCOVA = "(f) Cluster analysis of covariance, $K-4$ df")
stopifnot(setequal(unique(dfc$estimator), names(elab)))
pools3 <- c("SR-cluster", "SR-K8", "FULL")
gv <- function(e, lab, d, cc, col) vapply(pools3, function(pn) { r <- dfc[dfc$estimator == e & dfc$structure == lab & dfc$pool == pn & (if (d == "null") nul(dfc$delta) else alt(dfc$delta)) & abs(dfc$c - cc) < 1e-9, ]
  stopifnot(nrow(r) == 1); sg(r[[col]]) }, "")
t24 <- vapply(names(elab), function(e) paste0(elab[e], " & ", paste(gv(e, "independent", "null", 0, "reject"), collapse = " & "), " & ", paste(gv(e, "50km", "null", 0, "reject"), collapse = " & "), "\\\\"), "")
t25 <- vapply(names(elab), function(e) paste0(sub(" .*", "", elab[e]), " & ", paste(gv(e, "independent", "alt", 0, "bias"), collapse = " & "), " & ", paste(gv(e, "independent", "alt", 0, "reject"), collapse = " & "), " & ",
  paste(gv(e, "independent", "alt", 0.35, "reject"), collapse = " & "), "\\\\"), "")
writeLines(c(hd, t24), "additional_files_numbers/out/af2_table_2_4.tex"); writeLines(c(hd, t25), "additional_files_numbers/out/af2_table_2_5.tex")
cat("\n== 5. Tables 2.4 and 2.5 rows\n"); cat(gsub("\\$|\\\\\\\\", "", c(t24, t25)), sep = "\n")
cat(sprintf("Monte Carlo standard error of a rejection rate near 0.05 with 4,000 replicates: %.4f\n", sqrt(0.05 * 0.95 / 4000)))
cat("\n== 6. LaTeX rows written to additional_files_numbers/out/af2_table_2_1.tex to af2_table_2_5.tex\n")
