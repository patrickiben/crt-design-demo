#!/usr/bin/env Rscript
# From any directory: Rscript /path/to/reframe_runs/zero_effect/extract.R
# Recover exact test counts from the deposited four-decimal rates and their denominators.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
out <- dirname(normalizePath(script))
pkg <- normalizePath(file.path(out, "../.."))
site_labels <- c(SR = "Simple randomization", CR = "Balance", CRR = "Balance and low exposure")
pool_labels <- c("SR-cluster" = "All three resolutions", "SR-K8" = "All at $K=8$",
  FULL = "Full composite", "CR-cluster" = "Balance only", "CC-cluster" = "Leakage only",
  TRIM = "Balance and leakage", CORE = "Composite without topology",
  "SR-FULLmix" = "Composite partition mix", "SR-Spec8" = "Spectral at $K=8$")
analysis_labels <- c(naive = "All sites", corezone = "Most exposed excluded", adjusted = "Exposure-adjusted")

site_files <- c(independent = "supporting/PROPOSED_icc_site_MAP.csv",
  shared10 = "reframe_runs/step2/out/step2_site_spatial_spatial_range10_nrep1000.csv",
  shared50 = "reframe_runs/step2/out/step2_site_spatial_spatial_range50_nrep1000.csv")
cl_dir <- "reframe_runs/step4/out"
cluster_files <- file.path(cl_dir, paste0("step4_cluster_", c("site_c0_rangenone",
  "site_ladder_rangenone", "spatial_spatial_range10", "spatial_spatial_range50",
  "site_panel_rangenone"), "_nrep1500.csv"))
structures <- c("independent", "independent", "shared10", "shared50", "independent")

extract <- function(path, structure, group) {
  raw <- read.csv(file.path(pkg, path))
  use <- raw$delta == 0 & raw$icc == 0.05 & raw$c %in% c(0, 0.35)
  x <- raw[use, ]
  is_site <- group == "site"
  n <- if (is_site) x$n_lm else x$n_anc
  recorded <- if (is_site) x$reject_lm else x$reject_anc
  coverage <- if (is_site) x$cover_lm else x$cover_anc
  rejects <- round(n * recorded)
  attempts <- if (is_site) 1000L else 1500L
  # A reporting interval of width 0.0001 contains at most one integer count/n.
  tol <- 0.00005 + 1e-12
  stopifnot(!anyNA(n), n > 0L, n <= attempts, n * 2 * tol < 1,
            abs(rejects/n - recorded) <= tol, abs(1 - rejects/n - coverage) <= tol)
  if ("nrep" %in% names(x)) stopifnot(x$nrep == attempts)
  p <- rejects/n
  data.frame(group = group, design = if (is_site) x$design else x$pool,
    analysis = x$estimator, variance = structure, delta = x$delta, icc = x$icc,
    contamination = x$c, rejected = rejects, successful = n, attempted = attempts,
    rate = p, mcse = sqrt(p * (1 - p) / n), source_csv = path,
    source_row = which(use), stringsAsFactors = FALSE)
}
sites <- Map(extract, site_files, names(site_files), "site")
clusters <- Map(extract, cluster_files, structures, c(rep("cluster", 4), "partition"))
cells <- do.call(rbind, c(sites, clusters))
keys <- cells[c("group", "design", "analysis", "variance", "contamination")]
stopifnot(!anyDuplicated(keys), all(table(cells$group)[c("site", "cluster", "partition")] == c(54, 108, 32)))
stopifnot(setequal(cells$design[cells$group == "site"], names(site_labels)),
          setequal(cells$design[cells$group == "cluster"], names(pool_labels)),
          all(cells$successful[cells$group == "site"] == 1000L),
          all(cells$successful[cells$group != "site" & cells$analysis == "naive"] == 1500L))
cells <- cells[do.call(order, keys), ]
write.csv(cells, file.path(out, "rejections.csv"), row.names = FALSE)

# Each table cell gives an integer numerator and its actual denominator.
table_tex <- function(group, design_labels, analyses) {
  cells_group <- cells[cells$group == group, ]
  result <- c("\\begin{tabular}{@{}llrrrrrr@{}}", "\\toprule",
    " & & \\multicolumn{2}{c}{Independent} & \\multicolumn{2}{c}{Shared, 10 km} & \\multicolumn{2}{c}{Shared, 50 km}\\\\",
    "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
    "Design & Analysis & $c=0$ & $0.35$ & $c=0$ & $0.35$ & $c=0$ & $0.35$\\\\",
    "\\midrule")
  for (design in names(design_labels)) {
    for (analysis in analyses) {
      x <- cells_group[cells_group$design == design & cells_group$analysis == analysis, ]
      x <- x[order(match(x$variance, names(site_files)), x$contamination), ]
      stopifnot(nrow(x) == 6)
      label <- if (analysis == analyses[1]) design_labels[[design]] else ""
      columns <- c(label, analysis_labels[[analysis]], paste(x$rejected, x$successful, sep = "/"))
      result <- c(result, paste0(paste(columns, collapse = " & "), "\\\\"))
    }
  }
  writeLines(c(result, "\\bottomrule", "\\end{tabular}"), file.path(out, paste0(group, "_rejections.tex")))
}
table_tex("site", site_labels, names(analysis_labels))
table_tex("cluster", pool_labels, c("naive", "corezone"))
cat("Verified 54 site cells, 108 cluster-pool cells and 32 independent-variance partition-panel cells.\n")
