#!/usr/bin/env Rscript
# Contamination strength above which whole clusters have the lower naive RMSE than a site design, for each variance structure.
# A calculation from simulated cells, not a simulation. Site bias: b35 * c / 0.35. Cluster bias: b0 + (b35 - b0) * c / 0.35.
# Variances from the c = 0 cells (RMSE^2 - bias^2). No sharing now uses the step 3 run A cells for the cluster rows.
P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
alt <- function(x) abs(x - log(0.5)) < 1e-3
dep <- rd(file.path(P, "supporting/PROPOSED_icc_site_MAP.csv")); dep <- dep[abs(dep$icc - 0.05) < 1e-9, ]
S <- list(none = dep, k10 = rd("step2/out/step2_site_spatial_spatial_range10_nrep1000.csv"), k50 = rd("step2/out/step2_site_spatial_spatial_range50_nrep1000.csv"))
C35 <- list(none = rd("step1/out/step1_icc_objectives_site_ladder_nrep1500.csv"), k10 = rd("step2/out/step2_cluster_spatial_spatial_range10_nrep1500.csv"), k50 = rd("step2/out/step2_cluster_spatial_spatial_range50_nrep1500.csv"))
C0 <- list(none = rd("step3/out/step3_cluster_site_c0_rangenone_nrep1500.csv"), k10 = C35$k10, k50 = C35$k50)
for (s in names(S)) for (sd_ in c("SR", "CRR")) {
  x <- S[[s]]; xs <- function(cc) x[x$design == sd_ & x$estimator == "naive" & alt(x$delta) & x$c == cc, ]
  bs <- xs(0.35)$bias_lm; vs <- xs(0)$rmse_lm^2 - xs(0)$bias_lm^2
  out <- sapply(unique(C35$none$pool), function(cd) {
    g <- function(L, cc) { y <- L[[s]]; y[y$pool == cd & y$estimator == "naive" & alt(y$delta) & y$c == cc, ] }
    b35 <- g(C35, 0.35)$bias_cl; b0 <- g(C0, 0)$bias_cl; vc <- g(C0, 0)$rmse_cl^2 - b0^2
    f <- function(z) (bs * z / 0.35)^2 + vs - (b0 + (b35 - b0) * z / 0.35)^2 - vc
    if (f(0) < 0 && f(0.7) > 0) uniroot(f, c(0, 0.7))$root else NA })
  cat(sprintf("%-4s sites %-3s: SD at c = 0 %.3f | clusters ahead above c = %.2f to %.2f across nine pools (uniform all %.2f, K = 8 %.2f, full composite %.2f)\n",
    s, sd_, sqrt(vs), min(out), max(out), out["SR-cluster"], out["SR-K8"], out["FULL"])) }
x <- C0$none; x <- x[x$estimator == "naive" & alt(x$delta), ]; cat(sprintf("no sharing, clusters, SD at c = 0: %.3f to %.3f\n", min(sqrt(x$rmse_cl^2 - x$bias_cl^2)), max(sqrt(x$rmse_cl^2 - x$bias_cl^2))))
