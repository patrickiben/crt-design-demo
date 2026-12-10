#!/usr/bin/env Rscript
# 2026-12-02. Step 4: every column of an earlier output must reproduce exactly in the step 4 output of the same cells.
# Usage: Rscript step4/compare_old_columns.R OLD.csv NEW.csv
a <- commandArgs(TRUE); old <- read.csv(a[1]); new <- read.csv(a[2])
key <- c("pool", "estimator", "delta", "c", "tau")
cols <- setdiff(intersect(names(old), names(new)), c(key, "range_km", "varstruct", "nrep", "seed"))
m <- merge(old, new, by = key, suffixes = c(".old", ".new"))
bad <- 0; for (cn in cols) { x <- m[[paste0(cn, ".old")]]; y <- m[[paste0(cn, ".new")]]; d <- !((is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & abs(x - y) < 1e-12)); bad <- bad + sum(d) }
seedok <- if ("seed" %in% names(old)) all(m$seed.old == m$seed.new) else NA
cat(sprintf("%s vs %s: %d old cells, %d new cells, %d matched, %d columns compared, %d mismatches, seeds equal: %s, new columns: %s\n",
  basename(a[1]), basename(a[2]), nrow(old), nrow(new), nrow(m), length(cols), bad, seedok, paste(setdiff(names(new), names(old)), collapse = " ")))

stopifnot(!anyDuplicated(old[key]), !anyDuplicated(new[key]), nrow(m) == nrow(old), nrow(m) == nrow(new), length(cols) > 0, bad == 0, isTRUE(seedok))
