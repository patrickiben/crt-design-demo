#!/usr/bin/env Rscript
# 2026-12-02. Numbers for Additional file 3 (the design engine and the ten-metric composite). Reads the deposited cache, the
# deposited supporting CSVs, two outputs of armswap_check/, and the engine's own weighting function; the claims were written
# first, in CLAIMS_TO_TEST_af3_before_run.txt. Writes the rows of Tables 3.1 to 3.6 (out/af3_table_3_*.tex).
# Run from the reframe folder with PKG set to the package root. Nothing is simulated or downloaded.
options(width = 220); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
OUT <- "additional_files_numbers/out"; stopifnot(dir.exists(OUT))
f3 <- function(x) ifelse(round(x * 1e4) %% 10 == 5, sprintf("%.4f", x), sprintf("%.3f", x))
sg <- function(x) { v <- f3(x); v <- sub("^-(0\\.0+)$", "\\1", v); sub("^-", "$-$", v) }
s3 <- function(x) vapply(x, function(v) { if (is.na(v)) return("--"); a <- abs(v); if (v == round(v) && a < 1e4) return(sprintf("%d", as.integer(v)))
  if (a >= 1e4) { e <- floor(log10(a)); return(sprintf("$%s\\times10^{%d}$", formatC(signif(v / 10^e, 3), format = "f", digits = 2), e)) }
  sub("\\.$", "", formatC(signif(v, 3), format = "fg", digits = 3, flag = "#")) }, "")
ic <- function(x) formatC(x, big.mark = ",", format = "d")
wr <- function(rows, k) { f <- file.path(OUT, sprintf("af3_table_3_%d.tex", k)); writeLines(rows, f); cat(sprintf("wrote %s (%d rows)\n", f, length(rows))) }
mets <- c("balance", "wasser", "euler", "persistence_gap", "vfe", "density_symmetry", "contam_auc", "spatial_mixing", "frontier_auc_exposure", "mobility_auc_leakage")
lab <- c("Population Balance", "Wasserstein Distance", "Euler Characteristic", "Persistence Gap", "Variational Free Energy", "Density Symmetry",
         "Contamination AUC", "Spatial Mixing", "Frontier Risk", "Mobility Network Leakage"); names(lab) <- mets
dc <- paste0("d_", mets); orient <- c(-1, -1, -1, -1, -1, 1, -1, -1, -1, -1); names(orient) <- mets

# ---- 0. The 57 sites: the engine's build (supporting/PROPOSED_design_selection_MAP.R, lines 36 to 41) redone on the cached
# survey points with two more columns, the records merged and the examined count with each survey counted once ----
gd <- readRDS(file.path(P, "cache/ds_foundation.rds"))$gd; n <- nrow(gd); stopifnot(n == 57)
pr <- as.data.frame(readRDS(file.path(P, "cache/map_pr_uganda.rds"))); if (is.null(pr$prev)) pr$prev <- pr$positive / pr$examined
w <- pr[is.finite(pr$year_start) & pr$year_start >= 2009 & is.finite(pr$latitude) & is.finite(pr$longitude) & is.finite(pr$examined) & pr$examined > 0 & is.finite(pr$prev), ]
w$key <- paste(round(w$latitude, 3), round(w$longitude, 3))
w$rep <- duplicated(paste(w$key, w$month_start, w$year_start, w$month_end, w$year_end, w$lower_age, w$upper_age, w$examined))
ag <- do.call(rbind, lapply(split(w, w$key), function(g) data.frame(lat = g$latitude[1], lon = g$longitude[1], rows = nrow(g), mass = sum(g$examined),
  once = sum(g$examined[!g$rep]), prev = sum(g$prev * g$examined) / sum(g$examined))))
ag <- ag[ag$mass >= 30 & ag$prev > 0 & ag$prev < 1, ]
stopifnot(nrow(ag) == n, isTRUE(all.equal(ag$lat, gd$village_lat)), isTRUE(all.equal(ag$lon, gd$village_long)), all(ag$mass == gd$hhDensity), isTRUE(all.equal(100 * ag$prev, gd$mrate_5)))
cat(sprintf("== 0. Sites: %d; merged from more than one record: %d; examined as used %d, each survey counted once %d\n", n, sum(ag$rows > 1), sum(ag$mass), sum(ag$once)))
gd$once <- ag$once; gd$water_prox <- 1 - (rank(gd$elevation) - 1) / (n - 1); gd$log_hh <- log(gd$hhDensity)
hav <- function(la1, lo1, la2, lo2) { R <- 6371; toR <- pi / 180; dphi <- (la2 - la1) * toR; dl <- (lo2 - lo1) * toR
  a <- sin(dphi / 2)^2 + cos(la1 * toR) * cos(la2 * toR) * sin(dl / 2)^2; 2 * R * asin(pmin(1, sqrt(a))) }
D <- outer(seq_len(n), seq_len(n), function(i, j) hav(gd$village_lat[i], gd$village_long[i], gd$village_lat[j], gd$village_long[j]))
Dn <- D; diag(Dn) <- Inf; nn <- apply(Dn, 1, min)

# ---- 1. Partitions and candidates ----
cat("\n== 1. Partitions and candidates\n")
R <- readRDS(file.path(P, "cache/ds_results.rds")); stopifnot(nrow(R) == 344, all(dc %in% names(R)))
R$part <- paste(R$method, R$k_value)
o <- order(-R$composite_score); K1 <- R[o, ][!duplicated(R$scheme_sig[o]), ]            # merged as the engine does; sorted by composite
cat(sprintf("rows %d; distinct site-level allocations %d\n", nrow(R), nrow(K1)))
top <- K1[1:40, ]
parts <- c("Ward 8", "CLARA 8", "Kmeans 8", "Spectral 8", "Kmeans 12", "Spectral 12", "Kmeans 16", "Spectral 16")
stopifnot(setequal(parts, unique(R$part)))
vfe_n <- tapply(R$vfe, R$part, function(x) length(unique(x)))
cat("distinct values of the Variational Free Energy metric per partition:", paste(names(vfe_n), vfe_n, sep = " ", collapse = "; "), "| in all 344 rows:", length(unique(R$vfe)), "\n")
cat("the engine's line:", trimws(grep("BIC\\(lm", readLines(file.path(P, "supporting/PROPOSED_design_selection_MAP.R")), value = TRUE)), "\n")
pt <- do.call(rbind, lapply(parts, function(p) { a <- R[R$part == p, ]; k <- K1[K1$part == p, ]
  data.frame(partition = p, scored = nrow(a), kept = nrow(k), top40 = sum(top$part == p), median_composite = median(k$composite_score),
             vfe = if (vfe_n[[p]] == 1) a$vfe[1] else NA, d_vfe = if (vfe_n[[p]] == 1) a$d_vfe[1] else NA) }))
print(data.frame(pt[1:4], lapply(pt[5:7], function(x) round(x, 4))), row.names = FALSE)
cat(sprintf("top 40 by K: %s; by partition at K = 8: %s\n", paste(names(table(top$k_value)), table(top$k_value), collapse = ", "),
  paste(names(table(top$part[top$k_value == 8])), table(top$part[top$k_value == 8]), collapse = ", ")))
alg <- c(Ward = "Ward", CLARA = "k-medoids (CLARA)", Kmeans = "k-means", Spectral = "Spectral")
wr(with(pt, sprintf("%s & %s & %d & %d & %d & %s & %s & %s\\\\", alg[sub(" .*", "", partition)], sub(".* ", "", partition), scored, kept, top40,
  sg(median_composite), s3(vfe), sg(d_vfe))), 1)
sdl <- sd(gd$village_long); sdt <- sd(gd$village_lat); la0 <- mean(gd$village_lat); lo0 <- mean(gd$village_long)
cat(sprintf("SD of longitude %.4f deg, of latitude %.4f deg (ratio %.3f); jitter 0.03 SD = %.4f deg (%.3f km) in longitude and %.4f deg (%.3f km) in latitude at the mean latitude\n",
  sdl, sdt, sdl / sdt, 0.03 * sdl, hav(la0, lo0, la0, lo0 + 0.03 * sdl), 0.03 * sdt, hav(la0, lo0, la0 + 0.03 * sdt, lo0)))
cat(sprintf("median nearest-neighbor distance %.4f km\n", median(nn)))
cat("HDBSCAN screen (supporting/PROPOSED_hdbscan_screen_MAP.csv):\n"); print(rd(file.path(P, "supporting/PROPOSED_hdbscan_screen_MAP.csv")), row.names = FALSE)
cat("CLARA at K = 12 (supporting/PROPOSED_text_claims_MAP.csv):\n"); tc <- rd(file.path(P, "supporting/PROPOSED_text_claims_MAP.csv"))
print(tc[grepl("^clara", tc$claim_id), c("claim_id", "value", "note")], row.names = FALSE)

# ---- 2. Weights: the engine's own function (lines found by name), its three factors, and the fusion ----
cat("\n== 2. Weights\n")
L <- readLines(file.path(P, "supporting/PROPOSED_design_selection_MAP.R")); i0 <- grep("^ensemble_weights <- function", L); stopifnot(length(i0) == 1, trimws(L[i0 + 9]) == "}")
eval(parse(text = L[i0:(i0 + 9)]))
eval(parse(text = c("ens_parts <- function(D){", L[(i0 + 1):(i0 + 7)], "list(critic = critic, entw = entw, stabw = stabw, rv = rv) }")))
bc <- c("mrate_5", "elevation", "log_hh", "water_prox"); set.seed(1); wb <- ensemble_weights(as.matrix(gd[, bc])); names(wb) <- bc
cat("covariate weights:", paste(sprintf("%s %.4f", bc, wb), collapse = "; "), "\n")
dm <- as.matrix(R[, dc]); set.seed(1); wm <- ensemble_weights(dm); names(wm) <- mets; set.seed(1); pp <- ens_parts(dm)
prof <- rd(file.path(P, "supporting/PROPOSED_selected_design_profile_MAP.csv")); stopifnot(identical(prof$metric, mets))
cat(sprintf("metric weights recomputed against the deposited profile file: largest difference %.2g (file rounds to 4 decimals)\n", max(abs(round(wm, 4) - prof$weight))))
cat(sprintf("variance of the mean rank over the 250 resamples, by column: largest %.3g; stability weights all equal 0.1: %s\n", max(apply(pp$rv, 2, var)), isTRUE(all.equal(pp$stabw, rep(0.1, 10)))))
cube <- (pp$critic * pp$entw)^(1/3); cube <- cube / sum(cube); sq <- sqrt(pp$critic * pp$entw); sq <- sq / sum(sq)
cat(sprintf("composite from the cube-root fusion: largest difference from the deposited composite %.2g; from the square-root fusion: %.4f\n",
  max(abs(dm %*% cube - R$composite_score)), max(abs(dm %*% sq - R$composite_score))))
print(data.frame(metric = mets, critic = round(pp$critic, 4), entropy = round(pp$entw, 4), weight = round(wm, 4)), row.names = FALSE)
pil <- c(1, 1, 2, 2, 2, 1, 3, 2, 3, 3); names(pil) <- mets
what <- c(balance = "arm means of four covariates, raw units", wasser = "arm quantiles of six standardized features",
  euler = "Voronoi cells of the treated arm", persistence_gap = "Rips complexes of each arm, in km", vfe = "residuals of a spatial smooth, cluster factor",
  density_symmetry = "site counts and Voronoi areas", contam_auc = "exponential kernel, 0.5 to 10 km; bootstrap",
  spatial_mixing = "the same profile at 10 and 2 km; bootstrap", frontier_auc_exposure = "buffers of 0.5 to 5 km; bootstrap",
  mobility_auc_leakage = "gravity flux, friction 1 to 3; bootstrap")
ord <- c("balance", "wasser", "density_symmetry", "euler", "persistence_gap", "spatial_mixing", "vfe", "contam_auc", "frontier_auc_exposure", "mobility_auc_leakage")
rows2 <- vapply(ord, function(m) sprintf("%d & %s & %s & %s & %s & %s & %s\\\\", pil[[m]], lab[[m]], what[[m]], ifelse(orient[[m]] > 0, "high", "low"),
  f3(pp$critic[match(m, mets)]), f3(pp$entw[match(m, mets)]), f3(wm[[m]])), "")
rows2 <- append(rows2, "\\midrule", after = 3); rows2 <- append(rows2, "\\midrule", after = 8); wr(rows2, 2)

# ---- 3. Defects ----
cat("\n== 3. Defects\n")
sh <- t(vapply(K1$scheme_sig, function(sig) { tr <- gd$village_code %in% strsplit(sig, "_")[[1]]
  vapply(bc, function(v) wb[[v]] * (mean(gd[[v]][tr]) - mean(gd[[v]][!tr]))^2, 0) }, numeric(4))); colnames(sh) <- bc
stopifnot(max(abs(sqrt(rowSums(sh)) - K1$balance)) < 1e-9)
es <- sh[, "elevation"] / rowSums(sh)
cat(sprintf("elevation share of the squared Population Balance, 331 candidates: min %.6f median %.6f max %.6f; pool leader %.6f\n", min(es), median(es), max(es), es[1]))
rho_wp <- cor(gd$water_prox, gd$elevation, method = "spearman"); cat(sprintf("Spearman correlation of water proximity with elevation: %.6f\n", rho_wp))
fz <- sum(K1$frontier_auc_exposure == 0); cat(sprintf("Frontier Risk exactly zero: %d of %d; sites with another site within 5 km: %d of %d; median nearest-neighbor distance %.4f km\n",
  fz, nrow(K1), sum(nn <= 5), n, median(nn)))
nul <- t(sapply(mets, function(m) { f <- lm(R[[m]] ~ R[[paste0("d_", m)]]); c(mean = unname(coef(f)[1]), sd = unname(orient[[m]] * coef(f)[2]), res = max(abs(residuals(f)))) }))
print(signif(nul, 6))
x <- K1$spatial_mixing; cat(sprintf("Spatial Mixing over the 331: median %.4f, share above 100 %.4f, maximum %.4g; null mean %.6g, null SD %.6g\n",
  median(x), mean(x > 100), max(x), nul["spatial_mixing", "mean"], nul["spatial_mixing", "sd"]))
cat(sprintf("Spatial Mixing gain of the 331: positive for %d, between 0.18 and 0.19 for %d; covariate SDs: %s\n", sum(K1$d_spatial_mixing > 0), sum(K1$d_spatial_mixing >= 0.18 & K1$d_spatial_mixing <= 0.19),
  paste(sprintf("%s %.4g", bc, vapply(gd[, bc], sd, 0)), collapse = "; ")))
sw <- rd("armswap_check/out/metric_swap_differences.csv"); print(sw, row.names = FALSE)
tl <- rd("armswap_check/out/pools_complement_tilt_noisefree.csv"); tl <- tl[tl$pool == "FULL", ]; stopifnot(nrow(tl) == 1)
cat(sprintf("top 40 of the composite (armswap_check): %d with their complement in the pool; treated minus control mean logit baseline %.4f\n", tl$with_complement, tl$tilt))
neg <- apply(as.matrix(top[, dc]) < 0, 1, any); mn <- which(as.matrix(top[, dc]) == min(as.matrix(top[, dc])), arr.ind = TRUE)
cat(sprintf("top 40: %d score below the null mean on at least one metric; lowest standardized gain %.4f (%s)\n", sum(neg), min(as.matrix(top[, dc])), dc[mn[1, 2]]))
cm <- cor(as.matrix(K1[, dc])); ev <- eigen(cm, only.values = TRUE)$values; up <- abs(cm[upper.tri(cm)]); mx <- which(abs(cm) == max(up), arr.ind = TRUE)[1, ]
cat(sprintf("331 candidates: mean |r| %.4f; largest |r| %.4f (%s, %s); participation ratio %.4f; components for 90%% of the variance %d\n",
  mean(up), max(up), dc[mx[1]], dc[mx[2]], sum(ev)^2 / sum(ev^2), which(cumsum(ev) / sum(ev) >= 0.9)[1]))
nov <- as.matrix(K1[, dc[-5]]) %*% wm[-5]; t40 <- K1$k_value[order(-nov)[1:40]]
cat(sprintf("top 40 with the Variational Free Energy term left out (other weights as they are): %s\n", paste(names(table(t40)), table(t40), collapse = ", ")))
pc <- function(x) sprintf("%.1f", 100 * x)
rows3 <- c(
  sprintf("Population Balance & Squared arm-mean differences in raw units, elevation in meters & Elevation supplied %s\\%% to %s\\%% of its square (median %s\\%%)\\\\", sprintf("%.1f", 100 * min(es)), sprintf("%.4f", 100 * max(es)), sprintf("%.2f", 100 * median(es))),
  sprintf("Water proximity (used by four metrics) & One minus the rank of elevation, scaled to $[0,1]$ & Spearman correlation with elevation %s; it marks low-lying sites, not water\\\\", sg(rho_wp)),
  sprintf("Euler Characteristic & Connected pieces of the treated arm's cells only ($b_0$) & Differed from the arm-swapped complement in %d of %d allocations at $K=8$, by up to %s pieces\\\\",
    sw$allocations_differing[sw$metric == "euler"], sw$of[sw$metric == "euler"], s3(sw$largest_raw_difference[sw$metric == "euler"])),
  sprintf("Variational Free Energy & BIC of the residuals on the cluster factor; the arm is not in the model & One value per partition (%d values in %d rows): it ranks partitions, not allocations, with the largest weight, %s\\\\",
    length(unique(R$vfe)), nrow(R), f3(wm[["vfe"]])),
  sprintf("Contamination AUC, Spatial Mixing, Mobility Network Leakage & Mean over two-arm resamples among six cluster draws per allocation & Each differed from the complement in %d of %d allocations at $K=8$\\\\",
    min(sw$allocations_differing[sw$metric %in% c("contam_auc", "spatial_mixing", "mobility_auc_leakage")]), sw$of[1]),
  sprintf("Spatial Mixing & A ratio whose denominator can be near zero (floor $10^{-6}$) & Null mean %s, standard deviation %s; median of the candidates %s; %s\\%% of them above 100\\\\",
    s3(nul["spatial_mixing", "mean"]), s3(nul["spatial_mixing", "sd"]), s3(median(x)), pc(mean(x > 100))),
  sprintf("Frontier Risk & Buffers up to 5~km, below the median nearest-neighbor distance (%s~km) & Zero for %d of the %d candidates\\\\", s3(median(nn)), fz, nrow(K1)),
  "Weighting & A bootstrap rank-stability factor & The mean rank of $N$ values is always $(N+1)/2$, so the factor is uniform and drops out\\\\",
  sprintf("Composite & Not symmetric in the arm labels (the Euler and bootstrap rows above) & %d of the top 40 had their complement in the pool; mean logit baseline %s higher in the treated arm\\\\", tl$with_complement, f3(tl$tilt)),
  sprintf("Composite & A weighted sum, so gains offset losses & %d of the top 40 scored below the null mean on at least one metric, by up to %s null standard deviations\\\\", sum(neg), f3(-min(as.matrix(top[, dc])))))
wr(rows3, 3)

# ---- 4. Leave-one-out and equal weights, recomputed (as in supporting/PROPOSED_loo_and_profile_MAP.R) ----
cat("\n== 4. Leave-one-out and equal weights\n")
comp <- as.numeric(as.matrix(K1[, dc]) %*% wm); stopifnot(which.max(comp) == 1); fr <- rank(-comp)
lo <- do.call(rbind, lapply(seq_along(mets), function(j) { rr <- rank(-as.numeric(as.matrix(K1[, dc[-j]]) %*% wm[-j]))
  data.frame(metric = mets[j], weight = wm[[j]], rho = cor(fr, rr, method = "spearman"), shift = mean(abs(fr - rr)), leader = rr[1]) }))
dep <- rd(file.path(P, "supporting/PROPOSED_loo_ablation_MAP.csv"))
cat(sprintf("against the deposited file: largest difference in rho %.2g, in rank shift %.2g; leader's rank identical: %s\n", max(abs(round(lo$rho, 4) - dep$spearman_rho)),
  max(abs(round(lo$shift, 2) - dep$mean_abs_rank_shift)), identical(as.integer(lo$leader), as.integer(dep$featured_rank_reduced))))
print(data.frame(lo[1], lapply(lo[2:4], function(v) round(v, 4)), lo[5]), row.names = FALSE)
cat(sprintf("mean rho %.4f; leader first in %d, second in %d\n", mean(lo$rho), sum(lo$leader == 1), sum(lo$leader == 2)))
ce <- as.numeric(as.matrix(K1[, dc]) %*% rep(0.1, 10)); re <- rank(-ce)
cat(sprintf("equal weights: leader's rank %d; top 40 in common %d; Spearman %.4f; equal-weight top 40 by K: %s\n", re[1], length(intersect(order(-comp)[1:40], order(-ce)[1:40])),
  cor(fr, re, method = "spearman"), paste(names(table(K1$k_value[order(-ce)[1:40]])), table(K1$k_value[order(-ce)[1:40]]), collapse = ", ")))
lo <- lo[order(-lo$weight), ]
wr(sprintf("%s & %s & %s & %s & %d\\\\", lab[lo$metric], f3(lo$weight), f3(lo$rho), sprintf("%.1f", lo$shift), as.integer(lo$leader)), 4)

# ---- 5. The pool leader ----
cat("\n== 5. The pool leader\n")
ld <- K1[1, ]; cat(sprintf("%s, composite %.4f; next: %s\n", ld$part, ld$composite_score, paste(sprintf("%s %.4f", K1$part[2:4], K1$composite_score[2:4]), collapse = "; ")))
best <- tapply(K1$composite_score, K1$part, max); print(round(sort(best, decreasing = TRUE), 4))
pf <- data.frame(metric = mets, weight = wm, raw = unlist(ld[mets]), mean = nul[, "mean"], sd = nul[, "sd"], Z = unlist(ld[dc]))
cat(sprintf("against the deposited profile file: largest relative difference in raw value %.2g, null mean %.2g, null SD %.2g; in Z %.2g\n",
  max(abs(signif(pf$raw, 5) - prof$raw_value) / pmax(abs(prof$raw_value), 1e-12)), max(abs(signif(pf$mean, 5) - prof$null_mean) / abs(prof$null_mean)),
  max(abs(signif(pf$sd, 5) - prof$null_sd) / prof$null_sd), max(abs(round(pf$Z, 3) - prof$Z))))
print(data.frame(pf[1], signif(pf[2:6], 6)), row.names = FALSE)
pf <- pf[match(ord, pf$metric), ]
wr(sprintf("%s & %s & %s & %s & %s & %s & %s\\\\", lab[pf$metric], ifelse(orient[pf$metric] > 0, "high", "low"), f3(pf$weight), s3(pf$raw), s3(pf$mean), s3(pf$sd), sg(pf$Z)), 5)
a <- as.integer(gd$village_code %in% strsplit(ld$scheme_sig, "_")[[1]]); p0 <- gd$mrate_5 / 100; L0 <- qlogis(p0)
Df <- pmax(D, 0.05); diag(Df) <- Inf; G <- outer(gd$hhDensity, gd$hhDensity) / Df^2; diag(G) <- 0; kap <- 0.5 * rowSums(G)
s <- 1 - exp(-rowSums(G * outer(a, a, "!=")) / kap)
arm <- data.frame(arm = c("Treatment", "Control"), sites = c(sum(a), sum(1 - a)), south = c(sum(a == 1 & gd$county == 1), sum(a == 0 & gd$county == 1)),
  north = c(sum(a == 1 & gd$county == 3), sum(a == 0 & gd$county == 3)), used = c(sum(gd$hhDensity[a == 1]), sum(gd$hhDensity[a == 0])),
  once = c(sum(gd$once[a == 1]), sum(gd$once[a == 0])), mean_p0 = c(mean(p0[a == 1]), mean(p0[a == 0])),
  wtd_p0 = c(weighted.mean(p0[a == 1], gd$hhDensity[a == 1]), weighted.mean(p0[a == 0], gd$hhDensity[a == 0])),
  wtd_once = c(weighted.mean(p0[a == 1], gd$once[a == 1]), weighted.mean(p0[a == 0], gd$once[a == 0])), mean_s = c(mean(s[a == 1]), mean(s[a == 0])))
print(data.frame(arm[1:6], lapply(arm[7:10], function(v) round(v, 4))), row.names = FALSE)
da <- rd(file.path(P, "supporting/PROPOSED_selected_design_arms_MAP.csv"))
cat(sprintf("against the deposited arms file: sites %s, examined %s, mean exposure %s\n", identical(as.integer(arm$sites), as.integer(da$sites)),
  identical(as.integer(arm$used), as.integer(da$examined_total)), identical(round(arm$mean_s, 3), da$mean_realized_exposure)))
cat(sprintf("treated minus control mean logit baseline %.4f; twice-recorded sites in the treated arm %d, in the control arm %d\n",
  mean(L0[a == 1]) - mean(L0[a == 0]), sum(a == 1 & ag$rows > 1), sum(a == 0 & ag$rows > 1)))
wr(with(arm, sprintf("%s & %d (%d/%d) & %s & %s & %s & %s & %s\\\\", arm, sites, south, north, ic(used), ic(once), f3(mean_p0), f3(wtd_p0), f3(mean_s))), 6)
