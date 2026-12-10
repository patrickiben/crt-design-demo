#!/usr/bin/env Rscript
# 2026-12-02, rewrite pass 2 (Results). Pulls the site-level numbers that Results quotes from their producer files, and
# computes the mean realized exposure of each design (no simulation: the exposure s depends only on the allocation).
# Run from reframe_runs/ with PKG set to the package root. Made in the working folder of the revision; this copy differs only in
# these two comment lines and in CCR_OUT. Nothing is downloaded; the package is only read.
options(width = 200); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = tempdir())   # the setup lines write nothing; this keeps the package unchanged
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
f3 <- function(x) formatC(x, format = "f", digits = 4)

# ---- 1. Site rows, site-level least squares (the lm columns), ICC 0.05 ----
files <- c(none = file.path(P, "supporting/PROPOSED_icc_site_MAP.csv"),
           k10 = "step2/out/step2_site_spatial_spatial_range10_nrep1000.csv",
           k50 = "step2/out/step2_site_spatial_spatial_range50_nrep1000.csv")
cat("== 1. Site rows, least squares on empirical logits, ICC 0.05 (four decimals as stored)\n")
for (s in names(files)) { d <- rd(files[[s]]); d <- d[abs(d$icc - 0.05) < 1e-9, ]
  for (cc in c(0, 0.35)) for (eff in c("null", "log0.5")) {
    x <- d[abs(d$c - cc) < 1e-9 & (if (eff == "null") abs(d$delta) < 1e-9 else abs(d$delta - log(0.5)) < 1e-3), ]
    x <- x[order(match(x$design, c("SR", "CR", "CRR")), match(x$estimator, c("naive", "corezone", "adjusted"))), ]
    stopifnot(nrow(x) == 9, all(x$n_lm == 1000))
    cat(sprintf("-- %s, c = %.2f, effect %s\n", s, cc, eff))
    print(data.frame(design = x$design, analysis = x$estimator, bias = f3(x$bias_lm), rmse = f3(x$rmse_lm),
                     coverage = f3(x$cover_lm), reject = f3(x$reject_lm)), row.names = FALSE) } }

# ---- 2. Ranges quoted in Results ----
cat("\n== 2. Ranges\n")
keep <- c("design", "estimator", "delta", "c", "icc", "n_lm", "bias_lm", "rmse_lm", "cover_lm", "reject_lm")   # the deposited file lacks the step 2 run columns
allsite <- do.call(rbind, lapply(names(files), function(s) { d <- rd(files[[s]])[, keep]; d$structure <- s; d[abs(d$icc - 0.05) < 1e-9, ] }))
adj <- allsite[allsite$estimator == "adjusted" & abs(allsite$c - 0.35) < 1e-9 & abs(allsite$delta - log(0.5)) < 1e-3, ]
cat(sprintf("spillover-adjusted, c = 0.35, effect log 0.5: bias %s to %s; RMSE %s to %s; power %s to %s\n",
  f3(min(adj$bias_lm)), f3(max(adj$bias_lm)), f3(min(adj$rmse_lm)), f3(max(adj$rmse_lm)), f3(min(adj$reject_lm)), f3(max(adj$reject_lm))))
for (s in names(files)) { a <- adj[adj$structure == s, ]
  cat(sprintf("  %s: coverage %s to %s; RMSE %s to %s\n", s, f3(min(a$cover_lm)), f3(max(a$cover_lm)), f3(min(a$rmse_lm)), f3(max(a$rmse_lm)))) }
nv <- allsite[allsite$estimator == "naive" & abs(allsite$c - 0.35) < 1e-9 & abs(allsite$delta - log(0.5)) < 1e-3, ]
cat(sprintf("naive site, c = 0.35: RMSE %s to %s\n", f3(min(nv$rmse_lm)), f3(max(nv$rmse_lm))))
t1 <- allsite[abs(allsite$c) < 1e-9 & abs(allsite$delta) < 1e-9, ]
for (e in c("naive", "corezone", "adjusted")) for (s in names(files)) { x <- t1[t1$estimator == e & t1$structure == s, ]
  cat(sprintf("Type I %-9s %-4s: %s to %s\n", e, s, f3(min(x$reject_lm)), f3(max(x$reject_lm)))) }

# ---- 3. Mean realized exposure s by design (equal site weights), from the setup lines of the step 2 scripts ----
src <- function(file, lines) { e <- new.env(); eval(parse(text = readLines(file)[lines]), e); e }
S <- src("step2/icc_site_step2.R", 12:54); C <- src("step2/icc_objectives_step2.R", 19:83)
ms <- function(E, a) { X <- E$G * outer(a, a, function(x, y) as.numeric(x != y)); mean(1 - exp(-rowSums(X) / E$kappa)) }
cat("\n== 3. Mean realized exposure s (equal site weights, averaged over the allocations of each design)\n")
site_ms <- c(SR = mean(vapply(S$SR_pool, function(j) ms(S, S$A[, j]), 0)), CR = mean(vapply(S$CR_pool, function(j) ms(S, S$A[, j]), 0)),
             CRR = mean(vapply(S$CRR_pool, function(j) ms(S, S$A[, j]), 0)))
cl_ms <- vapply(names(C$pools), function(pn) mean(vapply(C$pools[[pn]], function(j) ms(C, C$A_ds[, j]), 0)), 0)
print(round(c(site_ms, cl_ms), 6))
dep <- rd(file.path(P, "supporting/PROPOSED_objectives_pools_MAP.csv"))
cat("deposited mean_realized_exposure (PROPOSED_objectives_pools_MAP.csv):", paste(dep$pool, dep$mean_realized_exposure, collapse = "; "), "\n")
cat("check/float_check_output.txt, equal weights: SR 0.570, balance only 0.576, two-criterion 0.511\n")

# ---- 4. Monte Carlo standard errors for the Results tables (c = 0.35, effect log 0.5). Bias: empirical SD / sqrt(n), with
# the SD recovered from the stored RMSE and bias (both stored at four decimals, so these are close, not exact).
# Proportions: sqrt(p (1 - p) / n). ----
cat("\n== 4. Largest Monte Carlo standard errors in each Results table (c = 0.35, effect log 0.5)\n")
mc_b <- function(b, r, n) sqrt(n / (n - 1)) * sqrt(pmax(r^2 - b^2, 0)) / sqrt(n)
mc_p <- function(p, n) sqrt(p * (1 - p) / n)
pick35 <- function(d) d[abs(d$c - 0.35) < 1e-9 & abs(d$delta - log(0.5)) < 1e-3 & d$estimator %in% c("naive", "corezone"), ]
cl_files <- c(none = "step4/out/step4_cluster_site_ladder_rangenone_nrep1500.csv",
              k10 = "step4/out/step4_cluster_spatial_spatial_range10_nrep1500.csv",
              k50 = "step4/out/step4_cluster_spatial_spatial_range50_nrep1500.csv")
for (s in names(files)) {
  si <- pick35(rd(files[[s]])[, keep]); si <- si[si$design %in% c("SR", "CR", "CRR") & abs(si$icc - 0.05) < 1e-9, ]
  cl <- pick35(rd(cl_files[[s]])); cl <- cl[cl$pool %in% c("SR-cluster", "SR-K8", "FULL"), ]
  stopifnot(nrow(si) == 6, nrow(cl) == 6)
  cat(sprintf("%-4s sites: bias %.4f, coverage or power %.4f | clusters: bias %.4f, coverage or power %.4f (replicates %d to %d)\n", s,
    max(mc_b(si$bias_lm, si$rmse_lm, si$n_lm)), max(mc_p(c(si$cover_lm, si$reject_lm), si$n_lm)),
    max(mc_b(cl$bias_anc, cl$rmse_anc, cl$n_anc)), max(mc_p(c(cl$cover_anc, cl$reject_anc), cl$n_anc)), min(cl$n_anc), max(cl$n_anc))) }
pn <- pick35(rd("step4/out/step4_cluster_site_panel_rangenone_nrep1500.csv")); pn <- pn[grepl("^P-", pn$pool), ]
stopifnot(nrow(pn) == 16)
cat(sprintf("panel: bias %.4f (unadjusted %.4f), coverage or power %.4f (replicates %d to %d)\n", max(mc_b(pn$bias_anc, pn$rmse_anc, pn$n_anc)),
  max(with(pn[pn$estimator == "naive", ], mc_b(bias_anc, rmse_anc, n_anc))), max(mc_p(c(pn$cover_anc, pn$reject_anc), pn$n_anc)), min(pn$n_anc), max(pn$n_anc)))

# ---- 5. Cluster rows of Tables 1 and 2, read straight from the step 4 files (cluster ANCOVA columns, four decimals) ----
cat("\n== 5. Cluster rows, cluster ANCOVA, c = 0.35, effect log 0.5\n")
for (s in names(cl_files)) { cl <- pick35(rd(cl_files[[s]])); cl <- cl[cl$pool %in% c("SR-cluster", "SR-K8", "FULL"), ]
  cl <- cl[order(match(cl$pool, c("SR-cluster", "SR-K8", "FULL")), cl$estimator != "naive"), ]
  cat("--", s, "\n"); print(data.frame(pool = cl$pool, analysis = cl$estimator, bias = f3(cl$bias_anc), rmse = f3(cl$rmse_anc),
    coverage = f3(cl$cover_anc), power = f3(cl$reject_anc), replicates = cl$n_anc), row.names = FALSE) }
cat("\n== 6. Panel, cluster ANCOVA (c = 0.35 and c = 0, effect log 0.5; Type I at c = 0, no effect)\n")
pa <- rd("step4/out/step4_cluster_site_panel_rangenone_nrep1500.csv"); pa <- pa[grepl("^P-", pa$pool), ]
sel <- function(cc, eff, est) { x <- pa[abs(pa$c - cc) < 1e-9 & (if (eff == 0) abs(pa$delta) < 1e-9 else abs(pa$delta - log(0.5)) < 1e-3) & pa$estimator == est, ]
  x[order(x$pool), ] }
a <- sel(0.35, 1, "naive"); b <- sel(0, 1, "naive"); t0 <- sel(0, 0, "naive"); z <- sel(0.35, 1, "corezone")
stopifnot(identical(a$pool, b$pool), identical(a$pool, t0$pool), identical(a$pool, z$pool))
print(data.frame(partition = a$pool, bias = f3(a$bias_anc), rmse = f3(a$rmse_anc), coverage = f3(a$cover_anc), power = f3(a$reject_anc),
  power_c0 = f3(b$reject_anc), typeI_c0 = f3(t0$reject_anc), excl_bias = f3(z$bias_anc), excl_reps = z$n_anc), row.names = FALSE)
