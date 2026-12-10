# Ladder cells read from the deposited result files (no new runs). Usage: Rscript ladder_from_deposited.R <supporting dir>
d <- commandArgs(TRUE)[1]
s <- read.csv(file.path(d, "PROPOSED_icc_site_MAP.csv")); o <- read.csv(file.path(d, "PROPOSED_icc_objectives_MAP.csv"))
alt <- function(x) x[abs(x$delta + log(2)) < 0.01 & abs(x$c - 0.35) < 1e-6 & x$icc %in% c(0, 0.05), ]
s <- alt(s); o <- alt(o)
cat("SITE ALLOCATION, c = 0.35 (lm = site-level analysis, the unit randomized; reject_lm = power)\n")
print(s[order(s$icc, s$estimator, s$design), c("design","estimator","icc","bias","rmse","cover_binom","bias_lm","rmse_lm","cover_lm","reject_lm")], row.names = FALSE)
cat("\nWHOLE-CLUSTER ALLOCATION, c = 0.35 (cl = two-stage cluster-level analysis; reject_cl = power)\n")
print(o[order(o$icc, o$estimator), c("pool","estimator","icc","bias","rmse","cover_binom","bias_cl","rmse_cl","cover_cl","reject_cl","rmse_glmm","cover_glmm")], row.names = FALSE, digits = 4)
