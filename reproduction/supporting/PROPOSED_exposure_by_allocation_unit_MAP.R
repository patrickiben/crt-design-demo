#!/usr/bin/env Rscript
# ============================================================================
# PROPOSED_exposure_by_allocation_unit_MAP.R  (public-data edition)
# Producer for the realized cross-arm exposure figures quoted in Section 4.2 and the Discussion.
# Added 2026-09-06 after an external QC read asked why the main operating-characteristics tables and
# the inference-level ablation report such different coverage: they randomize different units.
#   site-level    : individual survey sites assigned to arms, balanced within latitude strata
#                   (the allocation space of PROPOSED_estimand_and_calibration_MAP.R)
#   cluster-level : whole candidate clusters assigned to arms
#                   (the allocation space of PROPOSED_inference_ablation_MAP.R)
# Reports mean s_i = mean(1 - exp(-e_i / kappa_i)) under each, on the identical geography and kernel.
# Run: CCR_OUT=supporting CCR_CACHE=cache Rscript supporting/PROPOSED_exposure_by_allocation_unit_MAP.R
# ============================================================================
suppressPackageStartupMessages({ library(stats) })
set.seed(20260906)
OUT   <- Sys.getenv("CCR_OUT", "."); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
CACHE <- Sys.getenv("CCR_CACHE", "cache")
NDRAW <- as.integer(Sys.getenv("NDRAW", "300"))
gd <- readRDS(file.path(CACHE, "ds_foundation.rds"))$gd
rf <- readRDS(file.path(CACHE, "ds_results.rds")); if (!is.data.frame(rf)) rf <- as.data.frame(rf)
# engine-faithful dedup: keep the best composite per allocation signature (the design engine ranks after this dedup)
o_ <- order(-rf$composite_score); rf <- rf[o_, , drop = FALSE][!duplicated(rf$scheme_sig[o_]), , drop = FALSE]
n  <- nrow(gd)
hav <- function(la1, lo1, la2, lo2) { R <- 6371; toR <- pi/180
  dphi <- (la2-la1)*toR; dl <- (lo2-lo1)*toR
  a <- sin(dphi/2)^2 + cos(la1*toR)*cos(la2*toR)*sin(dl/2)^2; 2*R*asin(pmin(1, sqrt(a))) }
D <- matrix(0, n, n)
for (i in 1:n) for (j in 1:n) if (i != j) D[i,j] <- hav(gd$village_lat[i], gd$village_long[i], gd$village_lat[j], gd$village_long[j])
Df <- pmax(D, 0.05); diag(Df) <- Inf
G <- outer(gd$hhDensity, gd$hhDensity) / (Df^2); diag(G) <- 0
kap <- 0.5 * rowSums(G); kap[kap <= 0] <- 1
expo <- function(a) { cg <- G * outer(a, a, function(x, y) as.numeric(x != y)); mean(1 - exp(-rowSums(cg)/kap)) }
strata <- split(seq_len(n), gd$county)
site_alloc <- function() { a <- integer(n); for (idx in strata) a[idx] <- sample(rep(c(1L,0L), length.out = length(idx))); a }
sv <- replicate(NDRAW, expo(site_alloc()))
A_ds <- sapply(rf$scheme_sig, function(sig) { tr <- as.integer(strsplit(sig, "_")[[1]]); as.integer(seq_len(n) %in% tr) })
cv <- apply(A_ds, 2, expo)
# the elite pool is the top 40 by the SHIPPED composite score, not by exposure and not by equal weights
sel <- read.csv(file.path(OUT, "PROPOSED_design_selection_MAP.csv"))
stopifnot(nrow(sel) == ncol(A_ds), isTRUE(all.equal(sort(sel$composite_score), sort(rf$composite_score), tolerance = 1e-6)))
elite <- order(-rf$composite_score)[1:40]
res <- data.frame(
  allocation_unit = c("site_level_random", "cluster_level_all_candidates", "cluster_level_elite40"),
  n_allocations   = c(NDRAW, ncol(A_ds), 40),
  mean_cross_arm_exposure = round(c(mean(sv), mean(cv), mean(cv[elite])), 3))
print(res, row.names = FALSE)
write.csv(res, file.path(OUT, "PROPOSED_exposure_by_allocation_unit_MAP.csv"), row.names = FALSE)
cat("wrote PROPOSED_exposure_by_allocation_unit_MAP.csv\n")
