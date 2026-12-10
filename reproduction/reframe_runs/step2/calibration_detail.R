# Which cells lost calibration, and power at no contamination. Usage: Rscript calibration_detail.R
options(width = 200)
for (rk in c(10, 50)) {
  st <- read.csv(sprintf("out/step2_site_spatial_spatial_range%d_nrep1000.csv", rk)); ct <- read.csv(sprintf("out/step2_cluster_spatial_spatial_range%d_nrep1500.csv", rk))
  cat(sprintf("===== range %d km =====\n", rk))
  s0 <- st[abs(st$delta) < 1e-9, c("design","estimator","c","n_lm","reject_lm","cover_lm","reject_quasi","cover_quasi","reject_glmm","cover_glmm")]
  cat("SITES, no treatment effect (Type I and coverage; lm = site-level least squares, quasi = quasi-binomial, glmm = site random intercept)\n"); print(s0[order(s0$c, s0$estimator, s0$design), ], row.names = FALSE)
  c0 <- ct[abs(ct$delta) < 1e-9 & abs(ct$c) < 1e-9, ]; cat(sprintf("CLUSTERS, c = 0, no effect, two-stage analysis: Type I %.3f to %.3f; naive %s\n", min(c0$reject_cl), max(c0$reject_cl), paste(sprintf("%s %.3f", c0$pool[c0$estimator=="naive"], c0$reject_cl[c0$estimator=="naive"]), collapse = ", ")))
  s1 <- st[abs(st$delta + log(2)) < 0.01 & abs(st$c) < 1e-9 & st$estimator == "naive", ]; c1 <- ct[abs(ct$delta + log(2)) < 0.01 & abs(ct$c) < 1e-9 & ct$estimator == "naive", ]
  cat(sprintf("POWER at c = 0 (no contamination), naive: sites %s | clusters %.3f to %.3f (K = 8 uniform %.3f, full composite %.3f)\n", paste(sprintf("%s %.3f", s1$design, s1$reject_lm), collapse = ", "), min(c1$reject_cl), max(c1$reject_cl), c1$reject_cl[c1$pool=="SR-K8"], c1$reject_cl[c1$pool=="FULL"]))
}
