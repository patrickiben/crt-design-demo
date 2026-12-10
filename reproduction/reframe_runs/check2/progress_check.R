#!/usr/bin/env Rscript
# Second Fable check, 2026-12-02. Reads result files already on disk and rebuilds the designs from the step 2 script
# copies (setup lines only, evaluated verbatim). No simulation, nothing downloaded, the package is only read.
options(width = 220); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = "check2")
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
site <- rbind(
  cbind(rd(file.path(P, "supporting/PROPOSED_icc_site_MAP.csv")), struct = "none", nrep = 1000),
  cbind(rd("step2/out/step2_site_spatial_spatial_range10_nrep1000.csv")[, 1:23], struct = "10km", nrep = 1000),
  cbind(rd("step2/out/step2_site_spatial_spatial_range50_nrep1000.csv")[, 1:23], struct = "50km", nrep = 1000))
site <- site[abs(site$icc - 0.05) < 1e-9, ]
clu <- rbind(
  cbind(rd("step1/out/step1_icc_objectives_site_ladder_nrep1500.csv")[, 1:21], struct = "none", nrep = 1500),
  cbind(rd("step2/out/step2_cluster_spatial_spatial_range10_nrep1500.csv")[, 1:21], struct = "10km", nrep = 1500),
  cbind(rd("step2/out/step2_cluster_spatial_spatial_range50_nrep1500.csv")[, 1:21], struct = "50km", nrep = 1500))
dep <- rd(file.path(P, "supporting/PROPOSED_icc_objectives_MAP.csv"))
alt <- function(x) abs(x - log(0.5)) < 1e-3   # the files store the effect rounded to four decimals
U <- rbind(
  data.frame(unit = "site", design = site$design, est = site$estimator, delta = site$delta, c = site$c, struct = site$struct,
             bias = site$bias_lm, rmse = site$rmse_lm, cover = site$cover_lm, reject = site$reject_lm, nrep = site$n_lm),
  data.frame(unit = "cluster", design = clu$pool, est = clu$estimator, delta = clu$delta, c = clu$c, struct = clu$struct,
             bias = clu$bias_cl, rmse = clu$rmse_cl, cover = clu$cover_cl, reject = clu$reject_cl, nrep = clu$n_cl))
U$sd <- sqrt(pmax(U$rmse^2 - U$bias^2, 0)); U$mcse_bias <- U$sd / sqrt(U$nrep)
ord <- c("SR","CR","CRR","SR-cluster","SR-K8","SR-FULLmix","SR-Spec8","CR-cluster","CC-cluster","TRIM","CORE","FULL")
U$design <- factor(U$design, ord); U$struct <- factor(U$struct, c("none","10km","50km"))
show <- function(d, cols) print(d[order(d$struct, d$design, d$est), cols], row.names = FALSE)

cat("\n== A. Ladder cells, c = 0.35, effect log 0.5, naive, unit-level analysis (bias, RMSE, SD, coverage, power, MC error of bias)\n")
show(U[alt(U$delta) & U$c == 0.35 & U$est == "naive", ], c("struct","unit","design","bias","rmse","sd","cover","reject","mcse_bias"))
cat("\n== B. Same cells, boundary-censored\n")
show(U[alt(U$delta) & U$c == 0.35 & U$est == "corezone", ], c("struct","unit","design","bias","rmse","sd","cover","reject","mcse_bias"))
cat("\n== C. No contamination, effect log 0.5 (SD and power with nothing biased)\n")
show(U[alt(U$delta) & U$c == 0, ], c("struct","unit","design","est","bias","rmse","sd","cover","reject"))
cat("\n== D. Type I error, no contamination, no effect, every design and analysis (MC error = sqrt(p(1-p)/nrep))\n")
d <- U[U$delta == 0 & U$c == 0, ]; d$mcse <- round(sqrt(d$reject * (1 - d$reject) / d$nrep), 4)
show(d, c("struct","unit","design","est","reject","mcse"))
cat("\n== E. Deposited cluster two-stage Type I with NO between-site variance at all (tau = 0), c = 0, no effect\n")
e <- dep[dep$tau == 0 & dep$delta == 0 & dep$c == 0 & dep$estimator != "adjusted", c("pool","estimator","reject_cl","n_cl")]
print(e, row.names = FALSE); cat(sprintf("range %.4f to %.4f\n", min(e$reject_cl), max(e$reject_cl)))
cat("\n== F. Site adjusted analysis, c = 0.35, effect log 0.5\n")
show(U[alt(U$delta) & U$c == 0.35 & U$est == "adjusted", ], c("struct","unit","design","bias","rmse","sd","cover","reject"))

# ---- rebuild designs from the script copies (setup lines only) ----
src <- function(file, lines) { e <- new.env(); eval(parse(text = readLines(file)[lines]), e); e }
S <- src("step2/icc_site_step2.R", 12:54)
C <- src("step2/icc_objectives_step2.R", 19:83)
cat("\n== G. Are the site rows and cluster rows built on the same 57 sites, counts, baselines and strata?\n")
os <- order(S$v$lat, S$v$lon); oc <- order(C$v$lat, C$v$lon)
cat(sprintf("max |lat diff| %.2e, max |lon diff| %.2e, max |N diff| %.3g, max |p0 diff| %.2e\n",
  max(abs(S$v$lat[os] - C$v$lat[oc])), max(abs(S$v$lon[os] - C$v$lon[oc])), max(abs(S$v$N[os] - C$v$N[oc])), max(abs(S$v$p0[os] - C$v$p0[oc]))))
cat("site-script strata:"); print(table(S$v$strat)); cat("cluster-script strata (county):"); print(table(C$v$strat))
cat("cross-table, same site order:\n"); print(table(site_script = S$v$strat[os], cluster_script = C$v$strat[oc]))

# ---- noise-free bias of each analysis for one allocation: outcome log-odds with no random effect and no binomial noise ----
cc <- 0.35; delta <- log(0.5)
eta_of <- function(E, a) { l0 <- qlogis(E$v$p0); eta0 <- l0 + delta * a
  X <- E$G * outer(a, a, function(x, y) as.numeric(x != y)); Ex <- rowSums(X); s <- 1 - exp(-Ex / E$kappa)
  eb <- ifelse(Ex > 0, (X %*% eta0)[, 1] / Ex, eta0); list(eta = (1 - cc * s) * eta0 + cc * s * eb, s = s) }
site_ols <- function(E, a, keep = NULL) { o <- eta_of(E, a); d <- data.frame(el = o$eta, arm = a, strat = factor(E$v$strat), p0 = qlogis(E$v$p0))
  if (!is.null(keep)) d <- d[o$s <= quantile(o$s, 0.70), ]
  coef(lm(el ~ arm + strat + p0, d))["arm"] - delta }
two_stage <- function(E, a, cl, wt = c("equal", "size")) { wt <- match.arg(wt); o <- eta_of(E, a)
  d <- data.frame(el = o$eta, arm = a, strat = factor(E$v$strat), p0 = qlogis(E$v$p0), cl = cl)
  both <- all(tapply(d$arm, d$strat, function(x) length(unique(x))) == 2)
  r <- residuals(lm(if (both) el ~ strat + p0 else el ~ p0, d))
  m <- tapply(r, d$cl, mean); ar <- tapply(d$arm, d$cl, function(x) x[1]); w <- if (wt == "equal") rep(1, length(m)) else as.numeric(table(d$cl))
  weighted.mean(m[ar == 1], w[ar == 1]) - weighted.mean(m[ar == 0], w[ar == 0]) - delta }
means <- function(E, a, cl = NULL) { s <- eta_of(E, a)$s
  c(site_equal = (mean(s[a == 1]) + mean(s[a == 0])) / 2,
    cluster_equal = if (is.null(cl)) NA else { m <- tapply(s, cl, mean); ar <- tapply(a, cl, function(x) x[1]); (mean(m[ar == 1]) + mean(m[ar == 0])) / 2 }) }
cat("\n== H. Noise-free naive bias at c = 0.35 by design (deterministic; compare with the simulated bias in A, structure 'none')\n")
set.seed(1); sr_idx <- sample(S$SR_pool, 2000)
for (nm in c("SR", "CR", "CRR")) { idx <- switch(nm, SR = sr_idx, CR = S$CR_pool, CRR = S$CRR_pool)
  b <- vapply(idx, function(j) site_ols(S, S$A[, j]), 0); m <- vapply(idx, function(j) means(S, S$A[, j])[1], 0)
  cat(sprintf("site %-4s (%4d allocations): mean exposure %.3f | noise-free bias, site-level least squares %.3f\n", nm, length(idx), mean(m), mean(b))) }
part <- C$part
res <- lapply(names(C$pools), function(pn) { idx <- C$pools[[pn]]
  w <- if (pn == "SR-FULLmix") { mx <- C$mix; (as.numeric(mx[part[idx]]) / sum(mx)) / as.numeric(table(part[idx])[part[idx]]) } else rep(1 / length(idx), length(idx))
  f <- function(fun) sum(w * vapply(idx, fun, 0))
  data.frame(pool = pn, n = length(idx),
    expo_site_equal = f(function(j) means(C, C$A_ds[, j], C$CL[, j])[1]), expo_cluster_equal = f(function(j) means(C, C$A_ds[, j], C$CL[, j])[2]),
    bias_two_stage = f(function(j) two_stage(C, C$A_ds[, j], C$CL[, j], "equal")),
    bias_two_stage_size_weighted = f(function(j) two_stage(C, C$A_ds[, j], C$CL[, j], "size")),
    bias_site_level_ols_same_allocations = f(function(j) site_ols(C, C$A_ds[, j]))) })
res <- do.call(rbind, res); res[3:7] <- round(res[3:7], 3); print(res, row.names = FALSE)

cat("\n== I. Each partition on its own (the panel of algorithms): allocations, clusters, noise-free naive bias, mean exposure\n")
pp <- do.call(rbind, lapply(sort(unique(part)), function(p) { idx <- which(part == p)
  sz <- as.numeric(table(C$CL[, idx[1]]))
  data.frame(partition = p, allocations = length(idx), K = C$rf$k_value[idx[1]], smallest_cluster = min(sz), largest_cluster = max(sz),
    expo_site_equal = round(mean(vapply(idx, function(j) means(C, C$A_ds[, j], C$CL[, j])[1], 0)), 3),
    bias_two_stage = round(mean(vapply(idx, function(j) two_stage(C, C$A_ds[, j], C$CL[, j], "equal"), 0)), 3),
    bias_size_weighted = round(mean(vapply(idx, function(j) two_stage(C, C$A_ds[, j], C$CL[, j], "size"), 0)), 3)) }))
print(pp, row.names = FALSE)
cat("methods in the full candidate file before de-duplication:\n"); print(table(C$rf_full$method, C$rf_full$k_value))

cat("\n== J. Contamination strength above which clusters beat sites on RMSE (rough: bias taken as proportional to c, variance from the c = 0 cells)\n")
for (st in c("10km", "50km")) for (sd_ in c("SR", "CRR")) for (cd in c("SR-cluster", "SR-K8", "FULL")) {
  g <- function(u, d, cv, col) U[U$unit == u & U$design == d & U$struct == st & U$est == "naive" & alt(U$delta) & U$c == cv, col]
  bs <- g("site", sd_, 0.35, "bias"); bc <- g("cluster", cd, 0.35, "bias"); vs <- g("site", sd_, 0, "rmse")^2; vc <- g("cluster", cd, 0, "rmse")^2
  cat(sprintf("%s: sites %-3s vs clusters %-10s  SD %.3f vs %.3f  -> clusters ahead on RMSE above c = %.2f\n", st, sd_, cd, sqrt(vs), sqrt(vc), 0.35 * sqrt(max(vc - vs, 0) / (bs^2 - bc^2)))) }

cat("\n== K. Replicates in which each analysis returned a result (of 1,000 site, 1,500 cluster): smallest count by structure and analysis\n")
print(aggregate(nrep ~ struct + unit + est, U, min), row.names = FALSE)
cat("cluster boundary-censored cells below 1,500:\n"); k <- U[U$unit == "cluster" & U$est == "corezone" & U$nrep < 1500, c("struct","design","delta","c","nrep")]; print(k[order(k$nrep), ][1:min(12, nrow(k)), ], row.names = FALSE); cat(nrow(k), "cells in all\n")
cat("\n== L. Cluster two-stage estimate with NO contamination (c = 0), effect log 0.5: is it unbiased before any contamination?\n")
l <- U[U$unit == "cluster" & alt(U$delta) & U$c == 0, ]; print(l[order(l$struct, l$est, l$design), c("struct","design","est","bias","mcse_bias")], row.names = FALSE)
cat("deposited, no between-site variance, c = 0, effect log 0.5:\n"); print(dep[dep$tau == 0 & alt(dep$delta) & dep$c == 0 & dep$estimator != "adjusted", c("pool","estimator","bias_cl","rmse_cl","n_cl")], row.names = FALSE)

cat("\n== M. Can the gravity mass change the ladder? Noise-free naive bias at c = 0.35 with the mass replaced (equal masses; the examined counts shuffled among sites, 20 times)\n")
cat("   Site rows: site-level least squares. Cluster rows: two-stage. Cluster designs are unchanged (built from coordinates; FULL keeps its deposited selection).\n")
mk <- function(E, dens) { G <- outer(dens, dens) / (E$Dfloor^2); diag(G) <- 0; list(v = E$v, G = G, kappa = 0.5 * rowSums(G)) }
map <- match(paste(C$v$lat, C$v$lon), paste(S$v$lat, S$v$lon)); stopifnot(!anyNA(map))
set.seed(2); sr500 <- sample(S$SR_pool, 500)
rung <- function(dens_S) { Es <- mk(S, dens_S); Ec <- mk(C, dens_S[map])
  flux <- 2 * colSums(S$A * (Es$G %*% (1 - S$A))); crr_new <- order(rank(S$bal_vec) + rank(flux))[1:40]
  sb <- function(idx) mean(vapply(idx, function(j) site_ols(Es, S$A[, j]), 0))
  cb <- function(pn) mean(vapply(C$pools[[pn]], function(j) two_stage(Ec, C$A_ds[, j], C$CL[, j], "equal"), 0))
  c(SR = sb(sr500), CRR_deposited_choice = sb(S$CRR_pool), CRR_rechosen = sb(crr_new), clusters_all = cb("SR-cluster"), clusters_K8 = cb("SR-K8"), clusters_FULL = cb("FULL")) }
base <- rung(S$v$dens); eq <- rung(rep(1, S$n))
sh <- t(vapply(1:20, function(i) rung(sample(S$v$dens)), base))
out <- rbind(examined_counts = base, equal_masses = eq, shuffled_mean = colMeans(sh), shuffled_min = apply(sh, 2, min), shuffled_max = apply(sh, 2, max))
print(round(out, 3))
cat(sprintf("shuffles in which every cluster row stays below the re-chosen two-criterion site row: %d of 20; smallest gap %.3f\n",
  sum(apply(sh[, 4:6], 1, max) < sh[, 3]), min(sh[, 3] - apply(sh[, 4:6], 1, max))))
