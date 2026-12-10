#!/usr/bin/env Rscript
# Step 3 comparison against the prediction and rule written before the run (step3/out/PREDICTION_AND_RULE_before_run.txt).
options(width = 220); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
f3 <- function(x) ifelse(round(x * 1e4) %% 10 == 5, sprintf("%.4f", x), sprintf("%.3f", x))
rg <- function(x) sprintf("%s to %s", f3(min(x)), f3(max(x)))
alt <- function(x) abs(x - log(0.5)) < 1e-3
A <- rd("step3/out/step3_cluster_site_c0_rangenone_nrep1500.csv"); B <- rd("step3/out/step3_cluster_site_panel_rangenone_nrep1500.csv")
ds <- rd(file.path(P, "supporting/PROPOSED_icc_site_MAP.csv")); ds <- ds[abs(ds$icc - 0.05) < 1e-9 & ds$c == 0, ]
s1 <- rd("step1/out/step1_icc_objectives_site_ladder_nrep1500.csv")
cat("RUN A: 36 cluster cells, no contamination, no sharing (all between-site variance at the site), ICC 0.05\n", nrow(A), "rows\n\n")
t1 <- A[A$delta == 0, c("pool","estimator","reject_cl","n_cl")]; t1$mcse <- round(sqrt(t1$reject_cl * (1 - t1$reject_cl) / t1$n_cl), 4)
cat("Type I error (no effect):\n"); print(t1[order(t1$estimator, t1$pool), ], row.names = FALSE)
cat(sprintf("range %s (naive %s, boundary-censored %s)\n", rg(t1$reject_cl), rg(t1$reject_cl[t1$estimator == "naive"]), rg(t1$reject_cl[t1$estimator == "corezone"])))
cat("\nEffect log 0.5, cluster rows:\n"); a1 <- A[alt(A$delta), c("pool","estimator","bias_cl","rmse_cl","cover_cl","reject_cl","n_cl")]; print(a1[order(a1$estimator, a1$pool), ], row.names = FALSE)
an <- a1[a1$estimator == "naive", ]; ac <- a1[a1$estimator == "corezone", ]
sn <- ds[alt(ds$delta) & ds$estimator == "naive", ]
cat(sprintf("\nnaive, clusters: bias %s, RMSE %s, coverage %s, power %s\n", rg(an$bias_cl), rg(an$rmse_cl), rg(an$cover_cl), rg(an$reject_cl)))
cat(sprintf("naive, sites (deposited, same structure): bias %s, RMSE %s, coverage %s, power %s\n", rg(sn$bias_lm), rg(sn$rmse_lm), rg(sn$cover_lm), rg(sn$reject_lm)))
cat(sprintf("boundary-censored, clusters: bias %s, RMSE %s, coverage %s, power %s, replicates with a result %d to %d\n", rg(ac$bias_cl), rg(ac$rmse_cl), rg(ac$cover_cl), rg(ac$reject_cl), min(ac$n_cl), max(ac$n_cl)))
cat("\nRULE A\n")
cat(sprintf("- Type I: largest %s -> %s\n", f3(max(t1$reject_cl)), if (max(t1$reject_cl) <= 0.085) "at or below 0.085: 'does not change' stands" else if (max(t1$reject_cl) > 0.090) "above 0.090: anti-conservative without sharing; say by how much" else "between 0.085 and 0.090: borderline; report the range"))
pw <- min(an$reject_cl); cat(sprintf("- Power: smallest naive %s -> %s\n", f3(pw), if (pw >= 0.95) "at or above 0.95: almost no power cost without sharing" else if (pw < 0.90) "below 0.90: clustering costs power even with independent sites" else "0.90 to 0.95: a small but real cost; give the range"))
gap <- max(an$rmse_cl) - max(sn$rmse_lm); gap_lo <- min(an$rmse_cl) - min(sn$rmse_lm)
cat(sprintf("- RMSE: clusters %s against sites %s; largest cluster minus largest site %.3f -> %s\n", rg(an$rmse_cl), rg(sn$rmse_lm), gap, if (max(an$rmse_cl) - min(sn$rmse_lm) <= 0.02) "within 0.02: about equal" else "more than 0.02: give the gap"))
cat("\nPrediction A was: Type I 0.045 to 0.085; naive bias 0.012 to 0.030; naive power 0.93 to 0.99; naive RMSE 0.13 to 0.15.\n")

cat("\n\nRUN B: the panel, each of the eight partitions as its own pool, no sharing, ICC 0.05\n", nrow(B), "rows\n")
pred <- c("P-CLARA-8" = 0.125, "P-Ward-8" = 0.127, "P-Kmeans-8" = 0.131, "P-Spectral-8" = 0.135, "P-Kmeans-12" = 0.141, "P-Spectral-12" = 0.154, "P-Kmeans-16" = 0.153, "P-Spectral-16" = 0.184)
ordr <- names(pred)
b35 <- B[alt(B$delta) & B$c == 0.35 & B$estimator == "naive", ]; b35 <- b35[match(ordr, b35$pool), ]
b35$mcse_bias <- sqrt(pmax(b35$rmse_cl^2 - b35$bias_cl^2, 0) / b35$n_cl); b35$predicted <- pred[b35$pool]; b35$diff <- b35$bias_cl - b35$predicted
cat("\nNaive, c = 0.35, effect log 0.5:\n"); print(transform(b35[, c("pool","bias_cl","predicted","diff","mcse_bias","rmse_cl","cover_cl","reject_cl","n_cl")], diff = round(diff, 4), mcse_bias = round(mcse_bias, 4)), row.names = FALSE)
cat(sprintf("largest |simulated - predicted| %.4f (tolerance 0.012)\n", max(abs(b35$diff))))
c35 <- B[alt(B$delta) & B$c == 0.35 & B$estimator == "corezone", ]; c35 <- c35[match(ordr, c35$pool), ]
cat("\nBoundary-censored, c = 0.35, effect log 0.5:\n"); print(c35[, c("pool","bias_cl","rmse_cl","cover_cl","reject_cl","n_cl")], row.names = FALSE)
b0 <- B[alt(B$delta) & B$c == 0, ]; b0 <- b0[order(b0$estimator, match(b0$pool, ordr)), ]
cat("\nNo contamination, effect log 0.5:\n"); print(b0[, c("pool","estimator","bias_cl","rmse_cl","cover_cl","reject_cl","n_cl")], row.names = FALSE)
z <- B[B$delta == 0, ]; z <- z[order(z$c, z$estimator, match(z$pool, ordr)), ]
cat("\nNo effect (Type I at c = 0; at c = 0.35 a rejection rate under contamination with no effect):\n"); print(z[, c("pool","estimator","c","reject_cl","n_cl")], row.names = FALSE)
cat(sprintf("Type I at c = 0, all 16 panel cells: %s\n", rg(z$reject_cl[z$c == 0])))
cat("\nBUILT-IN CHECK: Spectral 8 partition = deposited pool SR-Spec8 (step 1 run, c = 0.35, naive). Different seeds only.\n")
sp <- b35[b35$pool == "P-Spectral-8", ]; s8 <- s1[s1$pool == "SR-Spec8" & s1$estimator == "naive" & alt(s1$delta) & s1$c == 0.35, ]
chk <- data.frame(measure = c("bias","RMSE","coverage","power"), panel = c(sp$bias_cl, sp$rmse_cl, sp$cover_cl, sp$reject_cl), step1 = c(s8$bias_cl, s8$rmse_cl, s8$cover_cl, s8$reject_cl), tolerance = c(0.012, 0.012, 0.03, 0.03))
chk$diff <- round(chk$panel - chk$step1, 4); chk$within <- abs(chk$diff) <= chk$tolerance; print(chk, row.names = FALSE)
cat(if (all(chk$within)) "check passed\n" else "CHECK FAILED: stop and find out why before using any panel number\n")
cat("\nRULE B\n")
k8 <- b35$bias_cl[b35$pool %in% c("P-CLARA-8","P-Ward-8","P-Kmeans-8","P-Spectral-8")]; k16 <- b35$bias_cl[b35$pool %in% c("P-Kmeans-16","P-Spectral-16")]; k12 <- b35$bias_cl[b35$pool %in% c("P-Kmeans-12","P-Spectral-12")]
spread <- max(k8) - min(k8); g <- mean(k16) - mean(k8)
cat(sprintf("spread across the four algorithms at K = 8: %.4f (%s to %s); K = 12 mean %.4f; K = 16 mean minus K = 8 mean: %.4f\n", spread, f3(min(k8)), f3(max(k8)), mean(k12), g))
cat(if (spread < g) "-> the resolution matters more than the algorithm: stands\n" else "-> the algorithm matters on this map: name the best and worst\n")
cat(sprintf("same comparison within one algorithm: K-means 8/12/16 %s / %s / %s; Spectral 8/12/16 %s / %s / %s\n",
  f3(b35$bias_cl[b35$pool == "P-Kmeans-8"]), f3(b35$bias_cl[b35$pool == "P-Kmeans-12"]), f3(b35$bias_cl[b35$pool == "P-Kmeans-16"]),
  f3(b35$bias_cl[b35$pool == "P-Spectral-8"]), f3(b35$bias_cl[b35$pool == "P-Spectral-12"]), f3(b35$bias_cl[b35$pool == "P-Spectral-16"])))
