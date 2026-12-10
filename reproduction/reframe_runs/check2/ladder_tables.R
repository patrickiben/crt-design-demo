#!/usr/bin/env Rscript
# Builds the plan's ladder and calibration tables from the result files (2026-12-02, second check revision).
# A file value is printed at three decimals, except where its fourth decimal is 5: then all four are shown, so that
# no value already rounded by the run is rounded a second time across a tie.
options(width = 250); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
f3 <- function(x) ifelse(round(x * 1e4) %% 10 == 5, sprintf("%.4f", x), sprintf("%.3f", x))
alt <- function(x) abs(x - log(0.5)) < 1e-3
dep <- rd(file.path(P, "supporting/PROPOSED_icc_site_MAP.csv")); dep <- dep[abs(dep$icc - 0.05) < 1e-9, ]
S <- list(none = dep, k10 = rd("step2/out/step2_site_spatial_spatial_range10_nrep1000.csv"), k50 = rd("step2/out/step2_site_spatial_spatial_range50_nrep1000.csv"))
C <- list(none = rd("step1/out/step1_icc_objectives_site_ladder_nrep1500.csv"), k10 = rd("step2/out/step2_cluster_spatial_spatial_range10_nrep1500.csv"), k50 = rd("step2/out/step2_cluster_spatial_spatial_range50_nrep1500.csv"))
sg <- function(st, d, e, dl, cc, col) { x <- S[[st]]; x[x$design == d & x$estimator == e & (if (dl) alt(x$delta) else x$delta == 0) & x$c == cc, col] }
cg <- function(st, d, e, dl, cc, col) { x <- C[[st]]; x[x$pool == d & x$estimator == e & (if (dl) alt(x$delta) else x$delta == 0) & x$c == cc, col] }
rows <- list(c("site","SR","Sites, simple randomization"), c("site","CR","Sites, balance only"), c("site","CRR","Sites, two-criterion"),
             c("cluster","SR-cluster","Whole clusters, uniform over all three resolutions"), c("cluster","SR-K8","Whole clusters, uniform at K = 8"), c("cluster","FULL","Whole clusters, full ten-metric composite"))
get <- function(r, st, e, what) { if (r[1] == "site") sg(st, r[2], e, TRUE, 0.35, paste0(what, "_lm")) else cg(st, r[2], e, TRUE, 0.35, paste0(what, "_cl")) }
cat("TABLE 1 (no sharing)\n| Design | Naive bias | Naive RMSE | Naive coverage | Naive power | Boundary-censored bias | Boundary-censored RMSE | Boundary-censored coverage |\n|---|---:|---:|---:|---:|---:|---:|---:|\n")
for (r in rows) cat(sprintf("| %s | %s | %s | %s | %s | %s | %s | %s |\n", r[3], f3(get(r,"none","naive","bias")), f3(get(r,"none","naive","rmse")), f3(get(r,"none","naive","cover")), f3(get(r,"none","naive","reject")),
  f3(get(r,"none","corezone","bias")), f3(get(r,"none","corezone","rmse")), f3(get(r,"none","corezone","cover"))))
cat("\nTABLE 2 (shared, 10 km / 50 km)\n| Design | Naive bias | Naive RMSE | Naive coverage | Naive power | Boundary-censored RMSE | Boundary-censored coverage |\n|---|---|---|---|---|---|---|\n")
two <- function(r, e, what) paste(f3(get(r,"k10",e,what)), "/", f3(get(r,"k50",e,what)))
for (r in rows) cat(sprintf("| %s | %s | %s | %s | %s | %s | %s |\n", r[3], two(r,"naive","bias"), two(r,"naive","rmse"), two(r,"naive","cover"), two(r,"naive","reject"), two(r,"corezone","rmse"), two(r,"corezone","cover")))
cat("\nTABLE 3 (Type I error, c = 0, no effect); site cells read simple / balance only / two-criterion\n| Analysis | No sharing | Shared, 10 km | Shared, 50 km |\n|---|---|---|---|\n")
for (e in list(c("naive","Sites, naive"), c("corezone","Sites, boundary-censored"), c("adjusted","Sites, spillover-adjusted")))
  cat(sprintf("| %s | %s | %s | %s |\n", e[2], paste(sapply(c("SR","CR","CRR"), function(d) f3(sg("none", d, e[1], FALSE, 0, "reject_lm"))), collapse = " / "),
    paste(sapply(c("SR","CR","CRR"), function(d) f3(sg("k10", d, e[1], FALSE, 0, "reject_lm"))), collapse = " / "), paste(sapply(c("SR","CR","CRR"), function(d) f3(sg("k50", d, e[1], FALSE, 0, "reject_lm"))), collapse = " / ")))
rg <- function(x) sprintf("%s to %s", f3(min(x)), f3(max(x)))
cl0 <- function(st) { x <- C[[st]]; x$reject_cl[x$delta == 0 & x$c == 0] }
cat(sprintf("| Clusters, two-stage (naive and boundary-censored), nine pools | not run | %s | %s |\n", rg(cl0("k10")), rg(cl0("k50"))))
d0 <- rd(file.path(P, "supporting/PROPOSED_icc_objectives_MAP.csv"))
cat("\nFACTS\n")
e <- d0[d0$tau == 0 & d0$delta == 0 & d0$c == 0 & d0$estimator != "adjusted", ]; cat("cluster two-stage Type I, deposited, no between-site variance:", rg(e$reject_cl), "\n")
allc <- do.call(rbind, lapply(names(C), function(s) cbind(C[[s]][, c("pool","estimator","delta","c","bias_cl","rmse_cl","cover_cl","reject_cl","n_cl")], st = s)))
alls <- do.call(rbind, lapply(names(S), function(s) cbind(S[[s]][, c("design","estimator","delta","c","bias_lm","rmse_lm","cover_lm","reject_lm")], st = s)))
q <- function(d, col) rg(d[[col]])
cn <- allc[alt(allc$delta) & allc$c == 0.35 & allc$estimator == "naive", ]; sn <- alls[alt(alls$delta) & alls$c == 0.35 & alls$estimator == "naive", ]
cat("naive bias c=0.35: sites all designs", q(sn, "bias_lm"), "| two-criterion", q(sn[sn$design == "CRR", ], "bias_lm"), "| simple", q(sn[sn$design == "SR", ], "bias_lm"), "| clusters nine pools", q(cn, "bias_cl"), "\n")
cat("naive RMSE c=0.35: sites", q(sn, "rmse_lm"), "| clusters", q(cn, "rmse_cl"), "\n")
for (s in names(C)) cat(" ", s, ": cluster naive bias", q(cn[cn$st == s, ], "bias_cl"), "RMSE", q(cn[cn$st == s, ], "rmse_cl"), "power", q(cn[cn$st == s, ], "reject_cl"), "coverage", q(cn[cn$st == s, ], "cover_cl"),
  "| site naive RMSE", q(sn[sn$st == s, ], "rmse_lm"), "power", q(sn[sn$st == s, ], "reject_lm"), "\n")
cb <- allc[alt(allc$delta) & allc$c == 0.35 & allc$estimator == "corezone", ]; cat("cluster boundary-censored c=0.35: RMSE", q(cb, "rmse_cl"), "power", q(cb, "reject_cl"), "coverage", q(cb, "cover_cl"), "bias", q(cb, "bias_cl"), "\n")
sa <- alls[alt(alls$delta) & alls$c == 0.35 & alls$estimator == "adjusted", ]
for (s in names(S)) cat(" ", s, ": site adjusted RMSE", q(sa[sa$st == s, ], "rmse_lm"), "coverage", q(sa[sa$st == s, ], "cover_lm"), "power", q(sa[sa$st == s, ], "reject_lm"), "bias", q(sa[sa$st == s, ], "bias_lm"), "\n")
s0 <- alls[alt(alls$delta) & alls$c == 0 & alls$estimator == "naive", ]; c0 <- allc[alt(allc$delta) & allc$c == 0 & allc$estimator == "naive", ]
for (s in c("k10","k50")) cat(" ", s, ": no contamination, naive RMSE sites", q(s0[s0$st == s, ], "rmse_lm"), "clusters", q(c0[c0$st == s, ], "rmse_cl"), "| power sites", q(s0[s0$st == s, ], "reject_lm"), "clusters", q(c0[c0$st == s, ], "reject_cl"), "| cluster bias", q(c0[c0$st == s, ], "bias_cl"), "\n")
cat("  none: no contamination, site naive RMSE", q(s0[s0$st == "none", ], "rmse_lm"), "bias", q(s0[s0$st == "none", ], "bias_lm"), "\n")
t1 <- alls[alls$delta == 0 & alls$c == 0 & alls$estimator != "naive" & alls$st != "none", ]; cat("site boundary-censored and adjusted Type I under sharing, all designs:", q(t1, "reject_lm"), "\n")
cat("cluster Type I under sharing:", rg(c(cl0("k10"), cl0("k50"))), "\n")
gap <- function(s) { x <- cn[cn$st == s, ]; sprintf("%.3f to %.3f", min(sn$reject_lm[sn$st == s & sn$design == "CRR"] - x$reject_cl), max(sn$reject_lm[sn$st == s & sn$design == "CRR"] - x$reject_cl)) }
cat("power gap, two-criterion site row minus each cluster pool: none", gap("none"), "| 10 km", gap("k10"), "| 50 km", gap("k50"), "\n")
c5 <- C$none[alt(C$none$delta) & C$none$c == 0.5 & C$none$estimator == "naive", c("pool","bias_cl")]; c35 <- C$none[alt(C$none$delta) & C$none$c == 0.35 & C$none$estimator == "naive", c("pool","bias_cl")]
m <- merge(c35, c5, by = "pool", suffixes = c("_035","_050")); m$ratio <- round(m$bias_cl_050 / m$bias_cl_035, 3); cat("cluster naive bias at c = 0.5 over c = 0.35 (proportional would be 1.429):\n"); print(m, row.names = FALSE)
z <- d0[d0$tau == 0 & alt(d0$delta) & d0$c == 0 & d0$estimator == "naive", ]; ds <- rd(file.path(P, "supporting/PROPOSED_icc_site_MAP.csv")); zs <- ds[ds$icc == 0 & alt(ds$delta) & ds$c == 0 & ds$estimator == "naive", ]
cat("deposited, no between-site variance, no contamination: naive RMSE clusters", rg(z$rmse_cl), "sites", rg(zs$rmse_lm), "\n")
cat(sprintf("share of the true effect: %.1f%% %.1f%% %.1f%% | clusters %.1f%% to %.1f%%\n", 100*0.2775/log(2), 100*0.2744/log(2), 100*0.2394/log(2), 100*min(cn$bias_cl[cn$st=="none"])/log(2), 100*max(cn$bias_cl[cn$st=="none"])/log(2)))

cat("\nCROSSOVER, redone: contamination strength above which clusters have the lower naive RMSE.\n")
cat("Site bias taken as b35 * c / 0.35. Cluster bias taken as b0 + (b35 - b0) * c / 0.35, with b0 its bias at c = 0. Variance from the c = 0 cells (RMSE^2 - bias^2).\n")
for (s in c("k10","k50")) for (sd_ in c("SR","CRR")) { out <- c()
  for (cd in unique(cn$pool)) {
    bs <- sn$bias_lm[sn$st == s & sn$design == sd_]; vs <- s0$rmse_lm[s0$st == s & s0$design == sd_]^2 - s0$bias_lm[s0$st == s & s0$design == sd_]^2
    b35 <- cn$bias_cl[cn$st == s & cn$pool == cd]; b0 <- c0$bias_cl[c0$st == s & c0$pool == cd]; vc <- c0$rmse_cl[c0$st == s & c0$pool == cd]^2 - b0^2
    f <- function(x) (bs * x / 0.35)^2 + vs - (b0 + (b35 - b0) * x / 0.35)^2 - vc
    out[cd] <- if (f(0) < 0 && f(0.7) > 0) uniroot(f, c(0, 0.7))$root else NA }
  cat(sprintf("%s, sites %-3s: %.2f to %.2f across the nine cluster pools (uniform all %.2f, K = 8 %.2f, full composite %.2f)\n", s, sd_, min(out), max(out), out["SR-cluster"], out["SR-K8"], out["FULL"])) }
chk <- function(s, sd_, cd, x) { bs <- sn$bias_lm[sn$st == s & sn$design == sd_]; b35 <- cn$bias_cl[cn$st == s & cn$pool == cd]
  c(site_rmse_035 = sn$rmse_lm[sn$st == s & sn$design == sd_], cluster_rmse_035 = cn$rmse_cl[cn$st == s & cn$pool == cd]) }
cat("check at the simulated strength 0.35 (clusters should be ahead): 50 km, two-criterion vs uniform all:", paste(names(chk("k50","CRR","SR-cluster")), chk("k50","CRR","SR-cluster"), collapse = "  "), "\n")
