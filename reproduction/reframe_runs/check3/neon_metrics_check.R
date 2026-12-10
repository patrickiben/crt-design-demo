#!/usr/bin/env Rscript
# 2026-12-02. Recomputes Neon's claims about the 57-site geometry and the ten-metric engine
# (check3/ASSESSMENT_SIM_REJECTION_AND_CLAUDE_REFRAME.md, lines 26, 30, 33). Reads the deposited cache only.
options(width = 200)
P <- Sys.getenv("P"); stopifnot(dir.exists(P)); FS <- file.path(P, "supporting/PROPOSED_design_selection_MAP.R")
gd <- readRDS(file.path(P, "cache/ds_foundation.rds"))$gd; n <- nrow(gd); stopifnot(n == 57)
R <- readRDS(file.path(P, "cache/ds_results.rds"))
# dedup as in section 8 of the script: per scheme_sig keep the row with the largest composite (first on ties)
R <- R[order(R$scheme_sig, -R$composite_score), ]; D1 <- R[!duplicated(R$scheme_sig), ]; cat("candidates after dedup:", nrow(D1), "\n")

cat("\n== 1. Site geometry (haversine as in the script)\n")
hav <- function(la1,lo1,la2,lo2){Rr<-6371;toR<-pi/180;dphi<-(la2-la1)*toR;dl<-(lo2-lo1)*toR; a<-sin(dphi/2)^2+cos(la1*toR)*cos(la2*toR)*sin(dl/2)^2;2*Rr*asin(pmin(1,sqrt(a)))}
D <- outer(seq_len(n), seq_len(n), function(i, j) hav(gd$village_lat[i], gd$village_long[i], gd$village_lat[j], gd$village_long[j])); diag(D) <- Inf
nn <- apply(D, 1, min); up <- D[upper.tri(D)]
cat(sprintf("median nearest-neighbor distance %.4f km; sites with a neighbor within 1 km: %d; within 3 km: %d; pairs: %d; pairs within 1 km: %d; within 3 km: %d\n",
  median(nn), sum(nn <= 1), sum(nn <= 3), length(up), sum(up <= 1), sum(up <= 3)))
m <- gd$hhDensity; G <- outer(m, m) / D^2; diag(G) <- 0; g <- G[upper.tri(G)]; o <- order(g, decreasing = TRUE)
cat(sprintf("gravity flux m_i m_j / d^2: top pair %.2f%%; top 5 pairs %.2f%%; top 10 pairs %.2f%%\n", 100*g[o[1]]/sum(g), 100*sum(g[o[1:5]])/sum(g), 100*sum(g[o[1:10]])/sum(g)))
ij <- which(upper.tri(G), arr.ind = TRUE)[o[1:5], ]; s5 <- sort(unique(c(ij))); cat("sites in the top 5 pairs:", length(s5), "; their examined counts:", paste(m[s5], collapse = ", "), "; distances of the 5 pairs (km):", paste(round(D[ij], 3), collapse = ", "), "\n")
cat("examined: median", median(m), "; these sites' share of all examined:", round(sum(m[s5]) / sum(m), 3), "\n")

cat("\n== 2. Frontier Risk (raw frontier_auc_exposure; buffer radii 0.5 to 5 km)\n")
cat(sprintf("exactly zero: %d of %d; at most 1e-12: %d\n", sum(D1$frontier_auc_exposure == 0), nrow(D1), sum(abs(D1$frontier_auc_exposure) <= 1e-12)))

cat("\n== 3. Spatial Mixing (stability_ratio = contamination at 10 km / max(contamination at 2 km, 1e-6))\n")
# d = orient * (x - mu) / sd with orient = -1, so x = mu - sd * d: recover the null mean and SD from the cache exactly
for (mt in c("spatial_mixing", "balance", "frontier_auc_exposure")) { f <- lm(D1[[mt]] ~ D1[[paste0("d_", mt)]]); cat(sprintf("%s: null mean %.6g, null SD %.6g (fit residual max %.2g)\n", mt, coef(f)[1], -coef(f)[2], max(abs(residuals(f))))) }
x <- D1$spatial_mixing; cat(sprintf("candidates: mean %.4g, SD %.4g, median %.4g, max %.4g, share above 100: %.3f\n", mean(x), sd(x), median(x), max(x), mean(x > 100)))

cat("\n== 4. Population Balance: share of its squared norm from each covariate\n")
L <- readLines(FS); i0 <- grep("^ensemble_weights <- function", L); eval(parse(text = L[i0:(i0 + 9)]))
gd$water_prox <- 1 - (rank(gd$elevation) - 1)/(n - 1); gd$log_hh <- log(gd$hhDensity)
bc <- c("mrate_5", "elevation", "log_hh", "water_prox"); set.seed(1); wb <- ensemble_weights(as.matrix(gd[, bc])); set.seed(2); wb2 <- ensemble_weights(as.matrix(gd[, bc]))
names(wb) <- bc; cat("weights:", paste(sprintf("%s %.4f", bc, wb), collapse = "; "), "| same under another seed:", isTRUE(all.equal(wb, wb2)), "\n")
sh <- t(sapply(D1$scheme_sig, function(sig) { tr <- gd$village_code %in% strsplit(sig, "_")[[1]]
  sapply(bc, function(v) wb[v] * (mean(gd[[v]][tr]) - mean(gd[[v]][!tr]))^2) })); colnames(sh) <- bc
cat(sprintf("recomputed balance matches the cache: max abs difference %.3g\n", max(abs(sqrt(rowSums(sh)) - D1$balance))))
fr <- sh / rowSums(sh); cat("elevation share of the squared norm: mean", round(mean(fr[, "elevation"]), 4), "median", round(median(fr[, "elevation"]), 4), "min", round(min(fr[, "elevation"]), 4), "\n")
cat("mean share of each covariate:", paste(sprintf("%s %.4f", bc, colMeans(fr)), collapse = "; "), "\n")
cat("pooled share (sum over candidates):", paste(sprintf("%s %.4f", bc, colSums(sh)/sum(sh)), collapse = "; "), "\n")
cat("covariate SDs:", paste(sprintf("%s %.3g", bc, sapply(gd[, bc], sd)), collapse = "; "), "\n")

cat("\n== 5. Definitions in the script (quoted)\n")
for (p in c("^wp <- 1 - \\(rank", "BIC\\(lm", "tg<-st_union", "stability_ratio=prof", "mean\\(rank\\(x\\)\\)")) { k <- grep(p, L); cat(sprintf("line %d: %s\n", k, substr(trimws(L[k]), 1, 170))) }
