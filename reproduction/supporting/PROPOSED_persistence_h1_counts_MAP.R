#!/usr/bin/env Rscript
# Diagram-emptiness audit of the Persistence-Gap metric in the SUPERSEDED coordinate space (unprojected degrees
# concatenated with elevation in metres, Rips cap 5), for every deposited candidate partition. Source for the
# manuscript's statement that the earlier build left 47% of arm diagrams empty (at least one empty arm in 91% of
# the 331 candidate designs). Inputs are the shipped cache files; partitions come from ds_results.rds (scheme_sig),
# which is row-aligned with the deposited supporting/PROPOSED_design_selection_MAP.csv.
suppressMessages(library(TDA))
CACHE <- Sys.getenv("CCR_CACHE", "cache"); OUT <- Sys.getenv("CCR_OUT", "supporting")
gd <- readRDS(file.path(CACHE, "ds_foundation.rds"))$gd
rf <- readRDS(file.path(CACHE, "ds_results.rds")); rf <- rf[!duplicated(rf$scheme_sig), ]
DEG <- cbind(gd$village_long, gd$village_lat, gd$elevation)          # the defective space, as shipped before 2026-09-05
h1 <- function(X) { d <- tryCatch(ripsDiag(X, maxdimension = 1, maxscale = 5, library = "GUDHI", printProgress = FALSE)$diagram,
                                   error = function(e) NULL); if (is.null(d)) return(NA_integer_); sum(d[, 1] == 1) }
out <- data.frame(row = seq_len(nrow(rf)), method = rf$method, k = rf$k_value, h1_T = NA_integer_, h1_C = NA_integer_, raw_gap = NA_real_)
for (i in seq_len(nrow(rf))) {
  tr <- as.integer(strsplit(rf$scheme_sig[i], "_")[[1]]); Tm <- DEG[tr, , drop = FALSE]; Cm <- DEG[-tr, , drop = FALSE]
  out$h1_T[i] <- h1(Tm); out$h1_C[i] <- h1(Cm)
  a <- ripsDiag(Tm, 1, 5, library = "GUDHI", printProgress = FALSE)$diagram; b <- ripsDiag(Cm, 1, 5, library = "GUDHI", printProgress = FALSE)$diagram
  out$raw_gap[i] <- tryCatch(wasserstein(a, b, p = 2, dimension = 1), error = function(e) NA_real_) }
write.csv(out, file.path(OUT, "PROPOSED_persistence_h1_counts_MAP.csv"), row.names = FALSE)
arms <- sum(out$h1_T == 0) + sum(out$h1_C == 0); one <- sum(out$h1_T == 0 | out$h1_C == 0); both <- sum(out$h1_T == 0 & out$h1_C == 0)
cat(sprintf("designs %d | arm diagrams %d | empty arm diagrams %d (%.1f%%) | designs with >=1 empty arm %d (%.1f%%) | both empty %d | near-identical (gap<0.01, both non-empty) %d\n",
  nrow(out), 2 * nrow(out), arms, 100 * arms / (2 * nrow(out)), one, 100 * one / nrow(out), both, sum(out$h1_T > 0 & out$h1_C > 0 & out$raw_gap < 0.01)))
