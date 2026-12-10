# Step 2 comparison. Usage: Rscript compare_step2.R <supporting dir> <step1 cluster csv>
a <- commandArgs(TRUE); sup <- a[1]; s1 <- read.csv(a[2]); dep_site <- read.csv(file.path(sup, "PROPOSED_icc_site_MAP.csv"))
alt <- function(x) abs(x$delta + log(2)) < 0.01; nul <- function(x) abs(x$delta) < 1e-9; near <- function(x, y) abs(x - y) < 1e-6
lab <- c("SR-cluster"="clusters, uniform, all three resolutions", "SR-K8"="clusters, uniform at K = 8", "SR-FULLmix"="clusters, uniform, composite's own mix",
         "SR-Spec8"="clusters, uniform, Spectral K = 8", "CR-cluster"="clusters, balance only", "CC-cluster"="clusters, leakage only", "TRIM"="clusters, balance + leakage",
         "CORE"="clusters, composite, no topology", "FULL"="clusters, full ten-metric composite")
slab <- c(SR = "sites, simple randomization", CR = "sites, balance only", CRR = "sites, two-criterion")
row <- function(l, b, r, cv, pw) sprintf("  %-42s bias %.3f  rmse %.3f  coverage %.3f  power %.3f\n", l, b, r, cv, pw)
verdict <- list()
for (rk in c("none", "10", "50")) {
  if (rk == "none") { st <- dep_site[near(dep_site$icc, 0.05), ]; ct <- s1; title <- "NO SHARED VARIANCE (step 1 reference: deposited site rows, step 1 cluster rows)" } else {
    st <- read.csv(sprintf("out/step2_site_spatial_spatial_range%s_nrep1000.csv", rk)); ct <- read.csv(sprintf("out/step2_cluster_spatial_spatial_range%s_nrep1500.csv", rk))
    title <- sprintf("HALF THE VARIANCE SHARED, RANGE %s KM (site cells %d, cluster cells %d)", rk, nrow(st), nrow(ct)) }
  cat("==========", title, "==========\n")
  for (e in c("naive", "corezone")) { cat(sprintf(" c = 0.35, treatment effect log 0.5, %s analysis at the unit randomized\n", e))
    for (d in names(slab)) { r <- st[alt(st) & near(st$c, 0.35) & st$design == d & st$estimator == e, ]; cat(row(slab[d], r$bias_lm, r$rmse_lm, r$cover_lm, r$reject_lm)) }
    for (p in names(lab)) { r <- ct[alt(ct) & near(ct$c, 0.35) & ct$pool == p & ct$estimator == e, ]; cat(row(lab[p], r$bias_cl, r$rmse_cl, r$cover_cl, r$reject_cl)) } }
  r <- st[alt(st) & near(st$c, 0.35) & st$estimator == "adjusted", ]
  cat(sprintf(" spillover-adjusted, sites: coverage %s; rmse %s (SR, CR, CRR)\n", paste(sprintf("%.3f", r$cover_lm[match(names(slab), r$design)]), collapse = ", "), paste(sprintf("%.3f", r$rmse_lm[match(names(slab), r$design)]), collapse = ", ")))
  if (rk != "none") {
    s0 <- st[nul(st) & near(st$c, 0) & st$estimator != "adjusted", ]; c0 <- ct[nul(ct) & near(ct$c, 0), ]; s0a <- st[nul(st) & near(st$c, 0) & st$estimator == "adjusted", ]
    cat(sprintf(" CALIBRATION, no contamination, no effect: sites Type I %.3f to %.3f, coverage %.3f to %.3f (adjusted: Type I %.3f to %.3f) | clusters Type I %.3f to %.3f, coverage %.3f to %.3f\n",
      min(s0$reject_lm), max(s0$reject_lm), min(s0$cover_lm), max(s0$cover_lm), min(s0a$reject_lm), max(s0a$reject_lm), min(c0$reject_cl), max(c0$reject_cl), min(c0$cover_cl), max(c0$cover_cl)))
    s35 <- st[nul(st) & near(st$c, 0.35) & st$estimator != "adjusted", ]; c35 <- ct[nul(ct) & near(ct$c, 0.35), ]
    cat(sprintf(" Type I with contamination on, no effect: sites %.3f to %.3f | clusters %.3f to %.3f\n", min(s35$reject_lm), max(s35$reject_lm), min(c35$reject_cl), max(c35$reject_cl)))
    g <- function(d, e, col) st[[col]][alt(st) & near(st$c, 0.35) & st$design == d & st$estimator == e]
    cn <- ct[alt(ct) & near(ct$c, 0.35) & ct$estimator == "naive", ]; cc <- ct[alt(ct) & near(ct$c, 0.35) & ct$estimator == "corezone", ]
    holds <- all(cn$bias_cl <= (2/3) * g("CRR", "naive", "bias_lm")) && all(cn$cover_cl > g("CRR", "naive", "cover_lm")) && all(cc$cover_cl > g("CRR", "corezone", "cover_lm"))
    reversed <- any(cn$bias_cl >= g("CRR", "naive", "bias_lm")) || any(cn$cover_cl <= g("CRR", "naive", "cover_lm")) || any(cc$cover_cl <= g("CRR", "corezone", "cover_lm"))
    calib_bad <- max(c(s0$reject_lm, c0$reject_cl)) > 0.10 || min(c(s0$cover_lm, c0$cover_cl)) < 0.90
    gap <- g("CRR", "naive", "reject_lm") - cn$reject_cl
    cat(sprintf(" RULE: bias limit %.3f (two-criterion site bias %.3f); cluster naive bias %.3f to %.3f; ladder holds: %s; order reversed: %s; calibration lost at c = 0: %s\n",
      (2/3) * g("CRR", "naive", "bias_lm"), g("CRR", "naive", "bias_lm"), min(cn$bias_cl), max(cn$bias_cl), holds, reversed, calib_bad))
    cat(sprintf(" POWER: two-criterion site row %.3f; cluster rows %.3f to %.3f; gap %.3f to %.3f\n\n", g("CRR", "naive", "reject_lm"), min(cn$reject_cl), max(cn$reject_cl), min(gap), max(gap)))
    verdict[[rk]] <- c(holds = holds, reversed = reversed, calib_bad = calib_bad, max_gap = max(gap)) } else cat("\n") }
cat("========== VERDICT ==========\n"); for (rk in names(verdict)) cat(sprintf(" range %s km: ladder holds %s | reversed %s | calibration lost %s | largest power gap %.3f\n", rk, as.logical(verdict[[rk]]["holds"]), as.logical(verdict[[rk]]["reversed"]), as.logical(verdict[[rk]]["calib_bad"]), verdict[[rk]]["max_gap"]))
mg <- max(sapply(verdict, function(x) x["max_gap"])); cat(sprintf(" power clause: %s\n", if (mg <= 0.05) "clustering costs little power (every gap within 0.05)" else if (mg > 0.10) "clustering costs power when variance is shared at the cluster scale (a gap above 0.10)" else "between the two thresholds (largest gap 0.05 to 0.10): say so with the numbers"))
