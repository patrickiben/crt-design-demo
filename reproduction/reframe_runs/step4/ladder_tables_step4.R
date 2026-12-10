#!/usr/bin/env Rscript
# 2026-12-02. The plan's ladder and calibration tables with cluster ANCOVA as the cluster analysis (Patrick's decision after
# step 4). Same layout and rounding rule as check2/ladder_tables.R; cluster rows now read the step 4 outputs, columns *_anc.
options(width = 250); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
f3 <- function(x) ifelse(round(x * 1e4) %% 10 == 5, sprintf("%.4f", x), sprintf("%.3f", x))
alt <- function(x) abs(x - log(0.5)) < 1e-3
rg <- function(x) sprintf("%s to %s", f3(min(x)), f3(max(x)))
dep <- rd(file.path(P, "supporting/PROPOSED_icc_site_MAP.csv")); dep <- dep[abs(dep$icc - 0.05) < 1e-9, ]
S <- list(none = dep, k10 = rd("step2/out/step2_site_spatial_spatial_range10_nrep1000.csv"), k50 = rd("step2/out/step2_site_spatial_spatial_range50_nrep1000.csv"))
C <- list(none = rbind(rd("step4/out/step4_cluster_site_c0_rangenone_nrep1500.csv"), rd("step4/out/step4_cluster_site_ladder_rangenone_nrep1500.csv")),
          k10 = rd("step4/out/step4_cluster_spatial_spatial_range10_nrep1500.csv"), k50 = rd("step4/out/step4_cluster_spatial_spatial_range50_nrep1500.csv"))
sg <- function(st, d, e, dl, cc, col) { x <- S[[st]]; v <- x[x$design == d & x$estimator == e & (if (dl) alt(x$delta) else x$delta == 0) & x$c == cc, col]; stopifnot(length(v) == 1); v }
cg <- function(st, d, e, dl, cc, col) { x <- C[[st]]; v <- x[x$pool == d & x$estimator == e & (if (dl) alt(x$delta) else x$delta == 0) & abs(x$c - cc) < 1e-9, col]; stopifnot(length(v) == 1); v }
rows <- list(c("site","SR","Sites, simple randomization"), c("site","CR","Sites, balance only"), c("site","CRR","Sites, two-criterion"),
             c("cluster","SR-cluster","Whole clusters, uniform over all three resolutions"), c("cluster","SR-K8","Whole clusters, uniform at K = 8"), c("cluster","FULL","Whole clusters, top 40 of the ten-metric composite"))
get <- function(r, st, e, what) { if (r[1] == "site") sg(st, r[2], e, TRUE, 0.35, paste0(what, "_lm")) else cg(st, r[2], e, TRUE, 0.35, paste0(what, "_anc")) }
cat("TABLE 1 (no sharing; clusters: ANCOVA)\n| Design | Naive bias | Naive RMSE | Naive coverage | Naive power | Boundary-censored bias | Boundary-censored RMSE | Boundary-censored coverage |\n|---|---:|---:|---:|---:|---:|---:|---:|\n")
for (r in rows) cat(sprintf("| %s | %s | %s | %s | %s | %s | %s | %s |\n", r[3], f3(get(r,"none","naive","bias")), f3(get(r,"none","naive","rmse")), f3(get(r,"none","naive","cover")), f3(get(r,"none","naive","reject")),
  f3(get(r,"none","corezone","bias")), f3(get(r,"none","corezone","rmse")), f3(get(r,"none","corezone","cover"))))
cat("\nTABLE 2 (shared, 10 km / 50 km; clusters: ANCOVA)\n| Design | Naive bias | Naive RMSE | Naive coverage | Naive power | Boundary-censored RMSE | Boundary-censored coverage |\n|---|---|---|---|---|---|---|\n")
two <- function(r, e, what) paste(f3(get(r,"k10",e,what)), "/", f3(get(r,"k50",e,what)))
for (r in rows) cat(sprintf("| %s | %s | %s | %s | %s | %s | %s |\n", r[3], two(r,"naive","bias"), two(r,"naive","rmse"), two(r,"naive","cover"), two(r,"naive","reject"), two(r,"corezone","rmse"), two(r,"corezone","cover")))
cat("\nTABLE 3 cluster rows (Type I error, c = 0, no effect, nine pools)\n")
cl0 <- function(st, e, col) { x <- C[[st]]; x[[col]][x$delta == 0 & x$c == 0 & x$estimator %in% e] }
for (e in list(list("naive", "naive"), list("corezone", "boundary-censored"), list(c("naive","corezone"), "both")))
  cat(sprintf("| Clusters, ANCOVA, %s | %s | %s | %s |   two-stage: %s | %s | %s\n", e[[2]], rg(cl0("none", e[[1]], "reject_anc")), rg(cl0("k10", e[[1]], "reject_anc")), rg(cl0("k50", e[[1]], "reject_anc")),
    rg(cl0("none", e[[1]], "reject_cl")), rg(cl0("k10", e[[1]], "reject_cl")), rg(cl0("k50", e[[1]], "reject_cl"))))
cat("all three structures, ANCOVA naive:", rg(unlist(lapply(names(C), function(s) cl0(s, "naive", "reject_anc")))), "| ANCOVA naive and boundary-censored:", rg(unlist(lapply(names(C), function(s) cl0(s, c("naive","corezone"), "reject_anc")))), "\n")
cat("\nFACTS (clusters: ANCOVA)\n")
allc <- do.call(rbind, lapply(names(C), function(s) cbind(C[[s]][, c("pool","estimator","delta","c","bias_anc","rmse_anc","cover_anc","reject_anc","n_anc")], st = s)))
alls <- do.call(rbind, lapply(names(S), function(s) cbind(S[[s]][, c("design","estimator","delta","c","bias_lm","rmse_lm","cover_lm","reject_lm")], st = s)))
q <- function(d, col) rg(d[[col]])
cn <- allc[alt(allc$delta) & abs(allc$c - 0.35) < 1e-9 & allc$estimator == "naive", ]; sn <- alls[alt(alls$delta) & alls$c == 0.35 & alls$estimator == "naive", ]
cat("naive bias c=0.35: sites", q(sn, "bias_lm"), "| two-criterion", q(sn[sn$design == "CRR", ], "bias_lm"), "| clusters nine pools", q(cn, "bias_anc"), "\n")
cat(sprintf("share of the effect: clusters %.1f%% to %.1f%%\n", 100*min(cn$bias_anc)/log(2), 100*max(cn$bias_anc)/log(2)))
for (s in names(C)) cat(" ", s, ": cluster naive bias", q(cn[cn$st == s, ], "bias_anc"), "RMSE", q(cn[cn$st == s, ], "rmse_anc"), "power", q(cn[cn$st == s, ], "reject_anc"), "coverage", q(cn[cn$st == s, ], "cover_anc"), "\n")
sall <- alls[alt(alls$delta) & alls$c == 0.35, ]
for (s in names(C)) cat(" ", s, ": RMSE check: largest cluster ANCOVA naive RMSE", f3(max(cn$rmse_anc[cn$st == s])), "vs smallest site RMSE over all designs and analyses", f3(min(sall$rmse_lm[sall$st == s])),
  "(", paste(sall[sall$st == s, ][which.min(sall$rmse_lm[sall$st == s]), c("design","estimator")], collapse = " "), ")\n")
cb <- allc[alt(allc$delta) & abs(allc$c - 0.35) < 1e-9 & allc$estimator == "corezone", ]; cat("cluster boundary-censored c=0.35: bias", q(cb, "bias_anc"), "RMSE", q(cb, "rmse_anc"), "power", q(cb, "reject_anc"), "coverage", q(cb, "cover_anc"), "replicates", q(cb, "n_anc"), "\n")
c0 <- allc[alt(allc$delta) & allc$c == 0 & allc$estimator == "naive", ]; s0 <- alls[alt(alls$delta) & alls$c == 0 & alls$estimator == "naive", ]
for (s in names(C)) cat(" ", s, ": no contamination: power sites", q(s0[s0$st == s, ], "reject_lm"), "clusters", q(c0[c0$st == s, ], "reject_anc"), "| RMSE sites", q(s0[s0$st == s, ], "rmse_lm"), "clusters", q(c0[c0$st == s, ], "rmse_anc"), "| cluster bias", q(c0[c0$st == s, ], "bias_anc"), "\n")
cat("no contamination, shared structures together: cluster power", q(c0[c0$st != "none", ], "reject_anc"), "RMSE", q(c0[c0$st != "none", ], "rmse_anc"), "\n")
gap <- function(s) { x <- cn[cn$st == s, ]; sprintf("%.3f to %.3f", min(sn$reject_lm[sn$st == s & sn$design == "CRR"] - x$reject_anc), max(sn$reject_lm[sn$st == s & sn$design == "CRR"] - x$reject_anc)) }
cat("power gap at c = 0.35, two-criterion site row minus each cluster pool: none", gap("none"), "| 10 km", gap("k10"), "| 50 km", gap("k50"), "\n")
sa <- alls[alt(alls$delta) & alls$c == 0.35 & alls$estimator == "adjusted", ]; cat("site spillover-adjusted c=0.35, all structures: RMSE", q(sa, "rmse_lm"), "power", q(sa, "reject_lm"), "| no sharing RMSE", q(sa[sa$st == "none", ], "rmse_lm"), "\n")
c5 <- C$none[alt(C$none$delta) & C$none$c == 0.5 & C$none$estimator == "naive", c("pool","bias_anc")]; c35 <- C$none[alt(C$none$delta) & C$none$c == 0.35 & C$none$estimator == "naive", c("pool","bias_anc")]
m <- merge(c35, c5, by = "pool", suffixes = c("_035","_050")); cat("ANCOVA naive bias at c = 0.5 over c = 0.35 (proportional would be 1.429):", rg(m$bias_anc_050 / m$bias_anc_035), "\n")
lim <- sapply(names(S), function(s) sg(s, "CRR", "naive", TRUE, 0.35, "bias_lm") * 2/3); cat("ladder rule margins:", paste(names(lim), f3(lim - tapply(cn$bias_anc, cn$st, max)[names(lim)])), "\n")
