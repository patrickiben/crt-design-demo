#!/usr/bin/env Rscript
# 2026-12-02. Step 4: the two-stage cluster analysis (deposited) against cluster ANCOVA on the same simulated trials, the rule
# set before the run (step4/out/PREDICTION_AND_RULE_before_run.txt), the ladder with each cluster analysis, the crossover
# strength, and the panel. Site-level rows are read unchanged from the deposited and step 2 site outputs.
# Run from the reframe folder with PKG set to the package root.
options(width = 220)
P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
alt <- function(x) abs(x - log(0.5)) < 1e-3; nul <- function(x) abs(x) < 1e-9
f3 <- function(x) ifelse(is.na(x), "NA", ifelse(round(x * 1e4) %% 10 == 5, sprintf("%.4f", x), sprintf("%.3f", x)))
rg <- function(x) paste(f3(min(x)), "to", f3(max(x)))
cl <- list(none = rbind(rd("step4/out/step4_cluster_site_c0_rangenone_nrep1500.csv"), rd("step4/out/step4_cluster_site_ladder_rangenone_nrep1500.csv")),
           k10 = rd("step4/out/step4_cluster_spatial_spatial_range10_nrep1500.csv"), k50 = rd("step4/out/step4_cluster_spatial_spatial_range50_nrep1500.csv"))
panel <- rd("step4/out/step4_cluster_site_panel_rangenone_nrep1500.csv")
dep <- rd(file.path(P, "supporting/PROPOSED_icc_site_MAP.csv")); dep <- dep[abs(dep$icc - 0.05) < 1e-9, ]
site <- list(none = dep, k10 = rd("step2/out/step2_site_spatial_spatial_range10_nrep1000.csv"), k50 = rd("step2/out/step2_site_spatial_spatial_range50_nrep1000.csv"))
lab <- c(none = "no sharing", k10 = "shared, 10 km", k50 = "shared, 50 km")
for (s in names(cl)) stopifnot(all(cl[[s]]$n_anc > 0), length(unique(cl[[s]]$pool)) == 9)
sel <- function(x, est, d, cc) x[x$estimator == est & (if (d == "null") nul(x$delta) else alt(x$delta)) & abs(x$c - cc) < 1e-9, ]
an <- c(two = "_cl", anc = "_anc"); anl <- c(two = "two-stage", anc = "ANCOVA")

cat("== 1. The rule set before the run (naive cells; limits: Type I 0.067, |bias| at c = 0 of 0.015)\n")
fail <- 0
for (s in names(cl)) { t1 <- sel(cl[[s]], "naive", "null", 0); b0 <- sel(cl[[s]], "naive", "null", 0); b1 <- sel(cl[[s]], "naive", "alt", 0)
  cat(sprintf("%-14s ANCOVA Type I %s (max pool %s); bias with no effect %s; bias with the effect %s\n", lab[s], rg(t1$reject_anc), t1$pool[which.max(t1$reject_anc)], rg(b0$bias_anc), rg(b1$bias_anc)))
  fail <- fail + sum(t1$reject_anc > 0.067) + sum(abs(b0$bias_anc) > 0.015) + sum(abs(b1$bias_anc) > 0.015) }
t1 <- sel(panel, "naive", "null", 0); b0 <- sel(panel, "naive", "null", 0); b1 <- sel(panel, "naive", "alt", 0)
cat(sprintf("%-14s ANCOVA Type I %s (max %s); bias with no effect %s; bias with the effect %s\n", "panel (8)", rg(t1$reject_anc), t1$pool[which.max(t1$reject_anc)], rg(b0$bias_anc), rg(b1$bias_anc)))
fail <- fail + sum(t1$reject_anc > 0.067) + sum(abs(b0$bias_anc) > 0.015) + sum(abs(b1$bias_anc) > 0.015)
cat(sprintf("cells past a limit: %d -> %s\n", fail, if (fail == 0) "the fix holds under the rule" else "THE FIX FAILS THE RULE: talk before anything else"))

cat("\n== 2. Calibration: Type I error with no contamination and no effect, nine pools (Monte Carlo error about 0.0056)\n")
for (e in c("naive", "corezone")) for (s in names(cl)) { x <- sel(cl[[s]], e, "null", 0)
  cat(sprintf("%-9s %-14s two-stage %s | ANCOVA %s\n", e, lab[s], rg(x$reject_cl), rg(x$reject_anc))) }

cat("\n== 3. Bias, RMSE, coverage and power, effect log 0.5, nine pools: two-stage | ANCOVA\n")
for (cc in c(0, 0.35, 0.5)) for (s in names(cl)) { x <- sel(cl[[s]], "naive", "alt", cc); if (!nrow(x)) next
  cat(sprintf("c = %.2f %-14s bias %s | %s; RMSE %s | %s; coverage %s | %s; power %s | %s\n", cc, lab[s], rg(x$bias_cl), rg(x$bias_anc), rg(x$rmse_cl), rg(x$rmse_anc),
    rg(x$cover_cl), rg(x$cover_anc), rg(x$reject_cl), rg(x$reject_anc))) }
cat("\nDifferences within each pool, ANCOVA minus two-stage, naive, effect log 0.5:\n")
for (cc in c(0, 0.35, 0.5)) for (s in names(cl)) { x <- sel(cl[[s]], "naive", "alt", cc); if (!nrow(x)) next
  cat(sprintf("c = %.2f %-14s bias %s; RMSE %s; power %s\n", cc, lab[s], rg(x$bias_anc - x$bias_cl), rg(x$rmse_anc - x$rmse_cl), rg(x$reject_anc - x$reject_cl))) }
cat("\nCore-zone, c = 0.35, effect log 0.5: two-stage | ANCOVA\n")
for (s in names(cl)) { x <- sel(cl[[s]], "corezone", "alt", 0.35)
  cat(sprintf("%-14s bias %s | %s; RMSE %s | %s; coverage %s | %s; power %s | %s; replicates kept %s | %s\n", lab[s], rg(x$bias_cl), rg(x$bias_anc), rg(x$rmse_cl), rg(x$rmse_anc),
    rg(x$cover_cl), rg(x$cover_anc), rg(x$reject_cl), rg(x$reject_anc), paste(min(x$n_cl), "to", max(x$n_cl)), paste(min(x$n_anc), "to", max(x$n_anc)))) }

cat("\n== 4. The ladder at c = 0.35, effect log 0.5, naive: bias / coverage / power\n")
cat("| Design | no sharing | shared, 10 km | shared, 50 km |\n|---|---|---|---|\n")
srow <- function(d) paste(sapply(names(site), function(s) { x <- sel(site[[s]][site[[s]]$design == d, ], "naive", "alt", 0.35); stopifnot(nrow(x) == 1)
  paste(f3(x$bias_lm), "/", f3(x$cover_lm), "/", f3(x$reject_lm)) }), collapse = " | ")
cat(sprintf("| Sites, simple randomization | %s |\n| Sites, two-criterion | %s |\n", srow("SR"), srow("CRR")))
for (k in names(an)) for (pp in c("SR-cluster", "SR-K8", "FULL")) cat(sprintf("| Clusters (%s), %s | %s |\n", anl[k], pp, paste(sapply(names(cl), function(s) {
  x <- sel(cl[[s]], "naive", "alt", 0.35); x <- x[x$pool == pp, ]; paste(f3(x[[paste0("bias", an[k])]]), "/", f3(x[[paste0("cover", an[k])]]), "/", f3(x[[paste0("reject", an[k])]])) }), collapse = " | ")))
cat("\nThe same ladder, bias / RMSE:\n| Design | no sharing | shared, 10 km | shared, 50 km |\n|---|---|---|---|\n")
srow2 <- function(d) paste(sapply(names(site), function(s) { x <- sel(site[[s]][site[[s]]$design == d, ], "naive", "alt", 0.35); paste(f3(x$bias_lm), "/", f3(x$rmse_lm)) }), collapse = " | ")
cat(sprintf("| Sites, simple randomization | %s |\n| Sites, two-criterion | %s |\n", srow2("SR"), srow2("CRR")))
for (k in names(an)) for (pp in c("SR-cluster", "SR-K8", "FULL")) cat(sprintf("| Clusters (%s), %s | %s |\n", anl[k], pp, paste(sapply(names(cl), function(s) {
  x <- sel(cl[[s]], "naive", "alt", 0.35); x <- x[x$pool == pp, ]; paste(f3(x[[paste0("bias", an[k])]]), "/", f3(x[[paste0("rmse", an[k])]])) }), collapse = " | ")))
cat("\nLadder rule (every cluster pool's naive bias at least a third below the two-criterion site row):\n")
for (s in names(cl)) { lim <- sel(site[[s]][site[[s]]$design == "CRR", ], "naive", "alt", 0.35)$bias_lm * 2/3; x <- sel(cl[[s]], "naive", "alt", 0.35)
  cat(sprintf("%-14s limit %s; largest cluster bias two-stage %s, ANCOVA %s; margin two-stage %s, ANCOVA %s\n", lab[s], f3(lim), f3(max(x$bias_cl)), f3(max(x$bias_anc)), f3(lim - max(x$bias_cl)), f3(lim - max(x$bias_anc)))) }

cat("\n== 5. Crossover strength: contamination above which whole clusters have the lower naive RMSE than a site design\n")
cat("(a calculation from simulated cells: site bias b35 * c / 0.35; cluster bias b0 + (b35 - b0) * c / 0.35; variances from the c = 0 cells)\n")
for (k in names(an)) for (s in names(cl)) for (sd_ in c("SR", "CRR")) {
  x <- site[[s]][site[[s]]$design == sd_, ]; bs <- sel(x, "naive", "alt", 0.35)$bias_lm; z0 <- sel(x, "naive", "alt", 0); vs <- z0$rmse_lm^2 - z0$bias_lm^2
  out <- sapply(unique(cl[[s]]$pool), function(pp) { g35 <- sel(cl[[s]], "naive", "alt", 0.35); g35 <- g35[g35$pool == pp, ]; g0 <- sel(cl[[s]], "naive", "alt", 0); g0 <- g0[g0$pool == pp, ]
    b35 <- g35[[paste0("bias", an[k])]]; b0 <- g0[[paste0("bias", an[k])]]; vc <- g0[[paste0("rmse", an[k])]]^2 - b0^2
    f <- function(zz) (bs * zz / 0.35)^2 + vs - (b0 + (b35 - b0) * zz / 0.35)^2 - vc
    if (f(0) < 0 && f(0.7) > 0) uniroot(f, c(0, 0.7))$root else if (f(0) >= 0) 0 else NA })
  cat(sprintf("%-9s %-14s sites %-3s: clusters ahead above c = %.2f to %.2f (uniform all %.2f, K = 8 %.2f, full composite %.2f)\n", anl[k], lab[s], sd_, min(out), max(out), out["SR-cluster"], out["SR-K8"], out["FULL"])) }

cat("\n== 6. The panel (no sharing): naive, effect log 0.5 unless stated; each cell is two-stage / ANCOVA\n")
cat("| Partition | Bias, c = 0.35 | RMSE | Coverage | Power | Power at c = 0 | Type I at c = 0 | Boundary-censored bias |\n|---|---|---|---|---|---|---|---|\n")
p35 <- sel(panel, "naive", "alt", 0.35); p0 <- sel(panel, "naive", "alt", 0); pn <- sel(panel, "naive", "null", 0); pc <- sel(panel, "corezone", "alt", 0.35)
p35 <- p35[order(p35$bias_anc), ]
for (pp in p35$pool) { a <- p35[p35$pool == pp, ]; b <- p0[p0$pool == pp, ]; t <- pn[pn$pool == pp, ]; z <- pc[pc$pool == pp, ]
  pr <- function(col) paste(f3(get(col, a)), "/", f3(get(sub("_cl", "_anc", col), a)))
  cat(sprintf("| %s | %s | %s | %s | %s | %s | %s | %s |\n", sub("^P-", "", gsub("-", " ", sub("^P-", "", pp))), pr("bias_cl"), pr("rmse_cl"), pr("cover_cl"), pr("reject_cl"),
    paste(f3(b$reject_cl), "/", f3(b$reject_anc)), paste(f3(t$reject_cl), "/", f3(t$reject_anc)), paste(f3(z$bias_cl), "/", f3(z$bias_anc)))) }
for (k in names(an)) { b <- p35[[paste0("bias", an[k])]]; k8 <- grepl("-8$", p35$pool); k16 <- grepl("-16$", p35$pool)
  cat(sprintf("%s: spread of bias across the four K = 8 algorithms %s; mean K = 16 minus mean K = 8 %s\n", anl[k], f3(max(b[k8]) - min(b[k8])), f3(mean(b[k16]) - mean(b[k8])))) }
