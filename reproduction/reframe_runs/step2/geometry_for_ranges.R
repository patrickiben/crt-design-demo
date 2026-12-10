# Geometry used to choose the two ranges of the shared spatial effect. Usage: Rscript geometry_for_ranges.R <deposited cluster script>
L <- readLines(commandArgs(TRUE)[1]); stop_at <- grep("^simulate_outcomes", L)[1] - 1
eval(parse(text = L[1:stop_at]))
Dn <- D; diag(Dn) <- NA
cat(sprintf("sites %d; median nearest neighbor %.2f km; median pairwise distance %.0f km; max %.0f km\n", n, median(apply(Dn, 1, min, na.rm = TRUE)), median(Dn[upper.tri(Dn)]), max(Dn, na.rm = TRUE)))
for (k in c(8, 12, 16)) { js <- which(rf$k_value == k); wd <- c(); bd <- c()
  for (p in unique(part[js])) { j <- which(part == p)[1]; cl <- CL[, j]; same <- outer(cl, cl, "=="); ut <- upper.tri(Dn)
    wd <- c(wd, Dn[ut & same]); bd <- c(bd, sapply(1:n, function(i) min(Dn[i, cl != cl[i]]))) }
  cat(sprintf("K = %2d: within-cluster pair distance median %.0f km (IQR %.0f to %.0f); each site's nearest site in another cluster, median %.1f km\n", k, median(wd), quantile(wd, .25), quantile(wd, .75), median(bd))) }
cat("site order check against the site-level script is not needed: each script builds the field from its own coordinates\n")
