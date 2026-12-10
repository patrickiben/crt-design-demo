#!/usr/bin/env Rscript
# Step 3 comparison against the prediction and rule written before the run (step3/out/PREDICTION_AND_RULE_before_run.txt).
options(width = 220); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
f3 <- function(x) ifelse(round(x * 1e4) %% 10 == 5, sprintf("%.4f", x), sprintf("%.3f", x))
rg <- function(x) sprintf("%s to %s", f3(min(x)), f3(max(x)))
alt <- function(x) abs(x - log(0.5)) < 1e-3
A <- rd("step3/out/step3_cluster_site_c0_rangenone_nrep1500.csv")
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

