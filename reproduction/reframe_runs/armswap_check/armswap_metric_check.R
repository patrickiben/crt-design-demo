#!/usr/bin/env Rscript
# 2026-12-02. Which of the ten stored metrics differ between a K = 8 allocation and its arm-swapped complement in the same
# partition? Reads only cache/ds_results.rds (the deposited scores; 344 rows). Predictions: out/CLAIMS_TO_TEST_metrics_before_run.txt.
# Run from the reframe folder with PKG set. Nothing is simulated or downloaded.
options(width = 200); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
f <- file.path(P, "cache/ds_results.rds"); stopifnot(file.exists(f)); r <- readRDS(f); n <- 57
key <- function(sig) paste(sort(as.integer(strsplit(sig, "_")[[1]])), collapse = "_")
comp <- function(sig) paste(setdiff(seq_len(n), as.integer(strsplit(sig, "_")[[1]])), collapse = "_")
r$key <- vapply(r$scheme_sig, key, ""); r$ckey <- vapply(r$scheme_sig, comp, ""); r$part <- paste(r$method, r$k_value)
k8 <- r[r$k_value == 8, ]
cat(sprintf("rows: %d in all; %d at K = 8 in %d partitions (%s)\n", nrow(r), nrow(k8), length(unique(k8$part)), paste(table(k8$part), collapse = ", ")))
j <- match(paste(k8$part, k8$ckey), paste(k8$part, k8$key)); stopifnot(!anyNA(j))
cat(sprintf("K = 8 allocations with their complement scored in the same partition: %d of %d\n", sum(!is.na(j)), nrow(k8)))
mets <- c("balance", "wasser", "euler", "persistence_gap", "vfe", "density_symmetry", "contam_auc", "spatial_mixing", "frontier_auc_exposure", "mobility_auc_leakage")
boot <- c("contam_auc", "spatial_mixing", "frontier_auc_exposure", "mobility_auc_leakage")
res <- do.call(rbind, lapply(c(mets, "composite_score"), function(m) { raw <- k8[[m]] - k8[[m]][j]
  d <- if (m == "composite_score") raw else k8[[paste0("d_", m)]] - k8[[paste0("d_", m)]][j]
  nz <- abs(raw) > 1e-9 * pmax(1, abs(k8[[m]]))
  data.frame(metric = m, bootstrap = m %in% boot, allocations_differing = sum(nz), of = nrow(k8),
             largest_raw_difference = signif(max(abs(raw)), 4), largest_standardized_difference = round(max(abs(d)), 4),
             zero_in_both = sum(k8[[m]] == 0 & k8[[m]][j] == 0)) }))
cat("\nBy metric: allocations whose value differs from their complement's (relative tolerance 1e-9), the largest differences,\n")
cat("and the allocations where the metric is zero for both the allocation and its complement\n")
print(res, row.names = FALSE)
cat(sprintf("\nfrontier_auc_exposure: zero in %d of the %d deduplicated candidates\n", sum(r$frontier_auc_exposure[!duplicated(r$scheme_sig)] == 0), sum(!duplicated(r$scheme_sig))))
cat("metrics that differ in at least one pair:", paste(res$metric[res$allocations_differing > 0 & res$metric != "composite_score"], collapse = ", "), "\n")
write.csv(res, "armswap_check/out/metric_swap_differences.csv", row.names = FALSE)

# ---- 2. Site designs: complements cannot be in the candidate space (15 of the 29 northern sites always treated). Mean
# baseline tilt and noise-free site least-squares bias with no effect at c = 0.35, as in check2/progress_check.R. ----
src <- function(file, lines) { e <- new.env(); eval(parse(text = readLines(file)[lines]), e); e }
Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = tempdir())
S <- src("step2/icc_site_step2.R", 12:54)
north <- S$strata[[which.max(lengths(S$strata))]]
cat(sprintf("\n== 2. Site designs. Strata sizes %s; treated per stratum in every allocation: %s\n", paste(lengths(S$strata), collapse = " and "),
  paste(unique(apply(S$A, 2, function(a) paste(vapply(S$strata, function(ix) sum(a[ix]), 0), collapse = " and "))), collapse = "; ")))
L0 <- qlogis(S$v$p0); tilt <- function(a) mean(L0[a == 1]) - mean(L0[a == 0])
eta_null <- function(a, cc = 0.35) { eta0 <- L0; X <- S$G * outer(a, a, function(x, y) as.numeric(x != y)); Ex <- rowSums(X)
  s <- 1 - exp(-Ex / S$kappa); eb <- ifelse(Ex > 0, (X %*% eta0)[, 1] / Ex, eta0); (1 - cc * s) * eta0 + cc * s * eb }
ols_null <- function(a) coef(lm(el ~ arm + strat + p0, data.frame(el = eta_null(a), arm = a, strat = factor(S$v$strat), p0 = L0)))[["arm"]]
for (d in c("SR", "CR", "CRR")) { idx <- S[[paste0(d, "_pool")]]
  cat(sprintf("%-3s %4d allocations: mean tilt %.4f; noise-free bias with no effect, c = 0.35: %.4f\n", d, length(idx),
    mean(vapply(idx, function(j) tilt(S$A[, j]), 0)), mean(vapply(idx, function(j) ols_null(S$A[, j]), 0)))) }
