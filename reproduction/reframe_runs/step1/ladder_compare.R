# Step 1 comparison. Usage: Rscript ladder_compare.R <supporting dir> <new cluster csv>
# Site rows: deposited PROPOSED_icc_site_MAP.csv (site-level least squares, the unit randomized).
# Cluster rows: deposited PROPOSED_icc_objectives_MAP.csv (variance split half cluster, half site) against the new run (all at the site).
a <- commandArgs(TRUE); sup <- a[1]; newf <- a[2]; options(width = 200)
site <- read.csv(file.path(sup, "PROPOSED_icc_site_MAP.csv")); dep <- read.csv(file.path(sup, "PROPOSED_icc_objectives_MAP.csv")); new <- read.csv(newf)
cat("new file:", newf, "| cells:", nrow(new), "| replicates:", unique(new$nrep), "| variance structure:", unique(new$varstruct), "\n")
cat("replicates kept by the cluster-level analysis (n_cl), range:", range(new$n_cl), "\n\n")
lab <- c("SR-cluster"="uniform, all three resolutions", "SR-K8"="uniform at K = 8", "SR-FULLmix"="uniform, composite's own mix", "SR-Spec8"="uniform, Spectral K = 8 partition",
         "CR-cluster"="balance only", "CC-cluster"="leakage only", "TRIM"="balance + leakage", "CORE"="composite, no topology", "FULL"="full ten-metric composite")
alt <- function(x) abs(x$delta + log(2)) < 0.01
for (cc in c(0.35, 0.5)) {
  cat(sprintf("================ c = %.2f, ICC 0.05, treatment effect log 0.5 ================\n", cc))
  s <- site[alt(site) & abs(site$c - cc) < 1e-6 & abs(site$icc - 0.05) < 1e-6, ]
  if (nrow(s)) { cat("SITE ALLOCATION (deposited; site-level analysis)\n")
    for (e in c("naive", "corezone")) for (d in c("SR", "CR", "CRR")) { r <- s[s$design == d & s$estimator == e, ]
      cat(sprintf("  %-4s %-9s bias %.3f  rmse %.3f  coverage %.3f  power %.3f\n", d, e, r$bias_lm, r$rmse_lm, r$cover_lm, r$reject_lm)) }
  } else cat("SITE ALLOCATION: no deposited cells at this contamination strength and ICC\n")
  cat("WHOLE-CLUSTER ALLOCATION (two-stage cluster-level analysis): deposited split  ->  all variance at the site\n")
  for (e in c("naive", "corezone")) for (p in names(lab)) {
    d <- dep[alt(dep) & abs(dep$c - cc) < 1e-6 & abs(dep$icc - 0.05) < 1e-6 & dep$pool == p & dep$estimator == e, ]
    n <- new[alt(new) & abs(new$c - cc) < 1e-6 & new$pool == p & new$estimator == e, ]
    cat(sprintf("  %-9s %-34s bias %.3f -> %.3f | rmse %.3f -> %.3f | coverage %.3f -> %.3f | power %.3f -> %.3f\n", e, lab[p], d$bias_cl, n$bias_cl, d$rmse_cl, n$rmse_cl, d$cover_cl, n$cover_cl, d$reject_cl, n$reject_cl)) }
  cat("TYPE I ERROR of the cluster-level analysis with contamination on and no treatment effect: deposited split -> all at the site\n")
  for (e in c("naive", "corezone")) { d <- dep[abs(dep$delta) < 1e-9 & abs(dep$c - cc) < 1e-6 & abs(dep$icc - 0.05) < 1e-6 & dep$estimator == e, ]; n <- new[abs(new$delta) < 1e-9 & abs(new$c - cc) < 1e-6 & new$estimator == e, ]
    cat(sprintf("  %-9s range over the nine pools: %.3f to %.3f -> %.3f to %.3f\n", e, min(d$reject_cl), max(d$reject_cl), min(n$reject_cl), max(n$reject_cl))) }
  cat("\n") }
# ---- the rule, written in REFRAME_PLAN.md before the run (c = 0.35) ----
s <- site[alt(site) & abs(site$c - 0.35) < 1e-6 & abs(site$icc - 0.05) < 1e-6, ]; g <- function(d, e, col) s[[col]][s$design == d & s$estimator == e]
n <- new[alt(new) & abs(new$c - 0.35) < 1e-6, ]; nn <- n[n$estimator == "naive", ]; nc <- n[n$estimator == "corezone", ]
cat("================ THE RULE (c = 0.35) ================\n")
cat(sprintf("site rows: naive bias SR %.3f, two-criterion %.3f; naive coverage %.3f, %.3f; boundary-censored coverage %.3f, %.3f\n", g("SR","naive","bias_lm"), g("CRR","naive","bias_lm"), g("SR","naive","cover_lm"), g("CRR","naive","cover_lm"), g("SR","corezone","cover_lm"), g("CRR","corezone","cover_lm")))
cat(sprintf("whole-cluster rows, all variance at the site: naive bias %.3f to %.3f; naive coverage %.3f to %.3f; boundary-censored coverage %.3f to %.3f\n", min(nn$bias_cl), max(nn$bias_cl), min(nn$cover_cl), max(nn$cover_cl), min(nc$cover_cl), max(nc$cover_cl)))
third <- max(nn$bias_cl) <= (2/3) * g("CRR","naive","bias_lm"); third_sr <- max(nn$bias_cl) <= (2/3) * g("SR","naive","bias_lm")
cat(sprintf("bias at least a third below the two-criterion site row (at most %.3f) for every pool: %s; below the simple-randomization site row (at most %.3f): %s\n", (2/3)*g("CRR","naive","bias_lm"), third, (2/3)*g("SR","naive","bias_lm"), third_sr))
cat(sprintf("smallest coverage gap over the two-criterion site row: naive %.3f, boundary-censored %.3f (rethink if below 0.10)\n", min(nn$cover_cl) - g("CRR","naive","cover_lm"), min(nc$cover_cl) - g("CRR","corezone","cover_lm")))
cat(sprintf("order reversed anywhere (a whole-cluster row with higher naive bias or lower coverage than the two-criterion site row): %s\n", any(nn$bias_cl >= g("CRR","naive","bias_lm")) || any(nn$cover_cl <= g("CRR","naive","cover_lm")) || any(nc$cover_cl <= g("CRR","corezone","cover_lm"))))
