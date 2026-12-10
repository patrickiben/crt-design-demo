#!/usr/bin/env Rscript
# Claude (Opus 5.5), 5 December 2026; paths set for stronger_designs/candidate_spread/ on 7 December 2026.
# Usage, from this folder: Rscript --vanilla spread_table.R IN_DIR PUBLISHED_GRID_DIR OUT_DIR
#   (run_all.zsh: IN_DIR = candidate_sets, PUBLISHED_GRID_DIR = ../grid, OUT_DIR = this folder)
# Between-candidate-set spread of the searched site design's headline cells, beside the within-set Monte Carlo error.
# Inputs (all in IN_DIR, written by replicate.R, crossings_redraw.R and crossings_summary.R):
#   rep_build.csv                        search design per candidate seed (noise-free bias, mean exposure, balance)
#   rep_batches.csv.gz                   c = 0.35, 400 batches of 200 per set and field, outcome seeds 55000000 + ...
#   crossings_by_catalog.csv             crossings on the 29-strength grid, 100 batches per set and field (seeds 77000000 + ...)
#   crossing_batches.csv.gz              the batches behind them (its c = 0.35 cells give a third check of the ordering)
# RMSE and paired MCSE follow reframe_runs/stronger_designs/summarise_grid.R lines 29-34 and 59-60.
args <- commandArgs(trailingOnly=TRUE); stopifnot(length(args)==3L)
ind <- args[1]; pubgrid <- args[2]; out <- args[3]; dir.create(out, showWarnings=FALSE, recursive=TRUE)
structures <- c("independent","shared10","shared50")
build <- read.csv(file.path(ind,"rep_build.csv"), stringsAsFactors=FALSE)
rep <- read.csv(file.path(ind,"rep_batches.csv.gz"), stringsAsFactors=FALSE)
cr <- read.csv(file.path(ind,"crossings_by_catalog.csv"), stringsAsFactors=FALSE)
grd <- read.csv(file.path(ind,"crossing_batches.csv.gz"), stringsAsFactors=FALSE)
grd <- grd[abs(grd$strength-.35) < 1e-9,]
seeds <- build$seed
clusters <- setdiff(unique(rep$design), "local_search")
stopifnot(length(seeds)==8L, length(clusters)==9L, nrow(rep)==8L*3L*10L*400L, nrow(grd)==8L*3L*10L*100L,
          all(cr$status=="one switch"), nrow(cr)==216L)
nse <- function(x) sd(x)/sqrt(length(x))
order_at <- function(z, k, s) {   # site vs the point-minimal cluster, and whether the site is below all nine
  get <- function(d) { v <- z[z$cand_seed==seeds[k] & z$structure==s & z$design==d,]; v[order(v$batch),] }
  loc <- get("local_search"); rl <- sqrt(mean(loc$mse))
  rc <- vapply(clusters, function(d) sqrt(mean(get(d)$mse)), 0)
  best <- names(which.min(rc)); alt <- get(best)
  stopifnot(identical(loc$batch, alt$batch))
  worst <- max(vapply(clusters, function(d) { a <- get(d); ra <- sqrt(mean(a$mse))
                 (rl-ra)/nse(loc$mse/(2*rl)-a$mse/(2*ra)) }, 0))
  c(site=rl, best_rmse=unname(rc[best]), diff=rl-unname(rc[best]),
    mcse=nse(loc$mse/(2*rl)-alt$mse/(2*sqrt(mean(alt$mse)))), below_all=as.numeric(all(rl < rc)),
    worst_z=worst, best=best)
}
rows <- list()
for (k in seq_along(seeds)) for (s in structures) {
  a <- order_at(rep, k, s); g <- order_at(grd, k, s)
  x <- cr[cr$cand_seed==seeds[k] & cr$structure==s,]
  rows[[length(rows)+1L]] <- data.frame(cand_seed=seeds[k], structure=s,
    noise_free_bias=build$fair_noise_free_bias[k], mean_exposure=build$mean_exposure[k],
    site_rmse=as.numeric(a["site"]), best_cluster=a["best"], best_cluster_rmse=as.numeric(a["best_rmse"]),
    site_minus_best=as.numeric(a["diff"]), paired_mcse=as.numeric(a["mcse"]), below_all_nine=as.numeric(a["below_all"]),
    grid_run_site_minus_best=as.numeric(g["diff"]), grid_run_below_all_nine=as.numeric(g["below_all"]),
    crossing_min=min(x$interpolated), crossing_max=max(x$interpolated),
    crossing_max_pool=x$cluster[which.max(x$interpolated)], row.names=NULL)
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(out,"spread_table.csv"), row.names=FALSE)
cat("Per candidate set (400-batch run at c = 0.35; crossings from the 100-batch grid run):\n")
for (s in structures) {
  cat(sprintf("\n%s\n  seed      nf-bias  exposure  site RMSE  best cluster      site-best (MCSE)      below 9? (grid run)  crossings\n", s))
  y <- tab[tab$structure==s,]
  for (i in seq_len(nrow(y))) with(y[i,], cat(sprintf("  %-8d  %.4f   %.3f     %.4f     %-10s %.4f  %+.4f (%.4f)    %s (%s)            %.3f-%.3f (%s)\n",
    cand_seed, noise_free_bias, mean_exposure, site_rmse, best_cluster, best_cluster_rmse, site_minus_best, paired_mcse,
    ifelse(below_all_nine==1,"yes","no"), ifelse(grid_run_below_all_nine==1,"yes","no"), crossing_min, crossing_max, crossing_max_pool)))
  cat(sprintf("  between-set SD of site - best: %.5f; mean within-set MCSE %.5f; sets below all nine: %d (grid run %d)\n",
              sd(y$site_minus_best), mean(y$paired_mcse), sum(y$below_all_nine), sum(y$grid_run_below_all_nine)))
  cat(sprintf("  crossings: lowest %.4f, highest %.4f; per-set highest ranges %.4f to %.4f\n",
              min(y$crossing_min), max(y$crossing_max), min(y$crossing_max), max(y$crossing_max)))
}
cr1 <- cr[cr$cand_seed==20260610,]
pub <- read.csv(file.path(pubgrid,"crossings.csv"), stringsAsFactors=FALSE)
m <- merge(cr1, pub, by=c("structure","cluster"), suffixes=c("","_pub"))
stopifnot(nrow(m)==27L)
ops <- list(
  sets=length(seeds),
  below_all_nine=setNames(lapply(structures, function(s) sum(tab$below_all_nine[tab$structure==s])), structures),
  below_all_nine_grid_run=setNames(lapply(structures, function(s) sum(tab$grid_run_below_all_nine[tab$structure==s])), structures),
  shared10_failing_diffs=tab$site_minus_best[tab$structure=="shared10" & tab$below_all_nine==0],
  shared10_failing_mcse=tab$paired_mcse[tab$structure=="shared10" & tab$below_all_nine==0],
  shared10_failing_pools=unname(tab$best_cluster[tab$structure=="shared10" & tab$below_all_nine==0]),
  between_sd=setNames(lapply(structures, function(s) sd(tab$site_minus_best[tab$structure==s])), structures),
  mean_mcse=setNames(lapply(structures, function(s) mean(tab$paired_mcse[tab$structure==s])), structures),
  site_minus_best=setNames(lapply(structures, function(s) tab$site_minus_best[tab$structure==s]), structures),
  crossing_lowest=setNames(lapply(structures, function(s) min(tab$crossing_min[tab$structure==s])), structures),
  crossing_highest=setNames(lapply(structures, function(s) max(tab$crossing_max[tab$structure==s])), structures),
  crossing_all=c(min(cr$interpolated), max(cr$interpolated)),
  crossing_per_set_highest=c(min(tapply(cr$interpolated, cr$cand_seed, max)), max(tapply(cr$interpolated, cr$cand_seed, max))),
  crossing_per_set_lowest=c(min(tapply(cr$interpolated, cr$cand_seed, min)), max(tapply(cr$interpolated, cr$cand_seed, min))),
  published_set_rerun_crossings=c(min(cr1$interpolated), max(cr1$interpolated)),
  published_set_rerun_max_abs_change=max(abs(m$interpolated-m$interpolated_pub)),
  published_set_rerun_inside_brackets=sum(m$interpolated >= m$resolved_lower_pub & m$interpolated <= m$resolved_upper_pub),
  unresolved_upper_brackets=sum(is.na(cr$resolved_upper)),
  noise_free_bias=range(build$fair_noise_free_bias), mean_exposure=range(build$mean_exposure))
writeLines(jsonlite::toJSON(ops, auto_unbox=TRUE, digits=NA, pretty=TRUE), file.path(out,"spread_operands.json"))
# Rows of the Additional file 1 table (input by the TeX file; no number is typed there).
f4 <- function(x) ifelse(x < 0, sprintf("$-%.4f$", -x), sprintf("$+%.4f$", x))
lines <- character()
for (k in seq_along(seeds)) {
  y <- tab[tab$cand_seed==seeds[k],]; y <- y[match(structures, y$structure),]
  x <- cr[cr$cand_seed==seeds[k],]
  lab <- if (seeds[k]==20260610) "20260610 (original)" else as.character(seeds[k])
  lines <- c(lines, sprintf("%s & %.3f & %.3f & %s & %s & %s & %.2f--%.2f\\\\", lab, y$noise_free_bias[1], y$mean_exposure[1],
    paste0(f4(y$site_minus_best[1]), " (", sprintf("%.4f", y$paired_mcse[1]), ")"),
    paste0(f4(y$site_minus_best[2]), " (", sprintf("%.4f", y$paired_mcse[2]), ")"),
    paste0(f4(y$site_minus_best[3]), " (", sprintf("%.4f", y$paired_mcse[3]), ")"),
    min(x$interpolated), max(x$interpolated)))
}
b1 <- tab[tab$structure=="independent",]
lines <- c(lines, "\\midrule",
  sprintf("Between-set SD & %.3f & %.3f & %.4f & %.4f & %.4f & \\\\", sd(b1$noise_free_bias), sd(b1$mean_exposure),
          ops$between_sd$independent, ops$between_sd$shared10, ops$between_sd$shared50),
  sprintf("Mean within-set MCSE & & & %.4f & %.4f & %.4f & \\\\", ops$mean_mcse$independent, ops$mean_mcse$shared10, ops$mean_mcse$shared50))
writeLines(lines, file.path(out,"table.tex"))
cat("\nwritten: spread_table.csv, spread_operands.json, table.tex\n")
