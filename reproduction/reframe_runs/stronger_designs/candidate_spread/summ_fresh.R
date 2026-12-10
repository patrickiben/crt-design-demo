#!/usr/bin/env Rscript
# Summarise 0.35 comparisons, package formulae from summarise_grid.R lines 43-65.
# Usage: Rscript --vanilla summ_fresh.R partB_fresh PKG_ROOT OUTDIR
# Variant of summ.R, a 100-batch summary script of 5 December that is not part of this deposit (Claude (Opus 5.5),
# 7 December 2026): 400 batches per cell instead of 100. Otherwise unchanged. Its part0 branch reads a file that is
# not in the package; run_all.zsh runs only the partB_fresh branch.
args <- commandArgs(trailingOnly=TRUE); mode <- args[1]; pkg <- args[2]; outdir <- args[3]
nse <- function(x) sd(x)/sqrt(length(x))
structures <- c("independent","shared10","shared50")
compare <- function(z, site="local_search") {
  others <- setdiff(unique(z$design), site); out <- list()
  for (s in structures) {
    L <- z[z$structure==s & z$design==site,]; L <- L[order(L$batch),]
    rl <- sqrt(mean(L$mse))
    for (d in others) {
      A <- z[z$structure==s & z$design==d,]; A <- A[order(A$batch),]
      stopifnot(identical(L$batch, A$batch), nrow(L)==400L)
      ra <- sqrt(mean(A$mse))
      out[[length(out)+1]] <- data.frame(structure=s, other=d,
        measure=c("rmse","bias"), local=c(rl,mean(L$bias)), other_estimate=c(ra,mean(A$bias)),
        local_minus_other=c(rl-ra, mean(L$bias-A$bias)),
        paired_mcse=c(nse(L$mse/(2*rl)-A$mse/(2*ra)), nse(L$bias-A$bias)))
    }
  }
  do.call(rbind,out)
}
if (mode == "part0") {
  z <- read.csv(file.path(outdir,"part0_batches_full.csv"), stringsAsFactors=FALSE)
  z <- z[abs(z$strength-.35)<1e-9,]
  m <- compare(z)
  st <- read.csv(file.path(pkg,"reframe_runs/stronger_designs/grid/moderate_comparisons.csv"), stringsAsFactors=FALSE)
  i <- match(paste(m$structure,m$other,m$measure), paste(st$structure,st$other,st$measure))
  stopifnot(!anyNA(i))
  m$stored_diff <- st$local_minus_other[i]; m$stored_mcse <- st$paired_mcse[i]
  m$abs_err_diff <- abs(m$local_minus_other-m$stored_diff); m$abs_err_mcse <- abs(m$paired_mcse-m$stored_mcse)
  write.csv(m, file.path(outdir,"part0_moderate_reproduced.csv"), row.names=FALSE)
  cat(sprintf("Part0: %d of %d stored rows (all 11 other designs x 3 structures x rmse/bias) compared; identical diffs %d; max abs err diff %.3e, mcse %.3e\n",
      nrow(m), nrow(st), sum(m$local_minus_other==m$stored_diff), max(m$abs_err_diff), max(m$abs_err_mcse)))
  print(m[m$other=="CORE", c("structure","measure","local_minus_other","stored_diff","paired_mcse")], digits=15, row.names=FALSE)
} else {
  f <- file.path(outdir, sprintf("%s_batches.csv.gz", mode))
  z <- read.csv(f, stringsAsFactors=FALSE)
  per <- do.call(rbind, lapply(split(z, z$catalogue), function(x) cbind(catalogue=x$catalogue[1], cand_seed=x$cand_seed[1], compare(x))))
  write.csv(per, file.path(outdir, sprintf("%s_per_catalogue.csv", mode)), row.names=FALSE)
  sp <- do.call(rbind, lapply(split(per, list(per$structure, per$other, per$measure), drop=TRUE), function(x)
    data.frame(structure=x$structure[1], other=x$other[1], measure=x$measure[1], n_catalogues=nrow(x),
      min=min(x$local_minus_other), max=max(x$local_minus_other), mean=mean(x$local_minus_other),
      between_sd=sd(x$local_minus_other), mean_within_mcse=mean(x$paired_mcse),
      n_negative=sum(x$local_minus_other<0), n_negative_by_2se=sum(x$local_minus_other < -2*x$paired_mcse))))
  sp <- sp[order(sp$measure, sp$structure, -sp$max),]
  write.csv(sp, file.path(outdir, sprintf("%s_spread.csv", mode)), row.names=FALSE)
  r <- per[per$measure=="rmse",]
  allp <- do.call(rbind, lapply(split(r, list(r$structure, r$catalogue)), function(x)
    data.frame(structure=x$structure[1], catalogue=x$catalogue[1], cand_seed=x$cand_seed[1],
      lower_than_all9=all(x$local_minus_other<0), lower_than_all9_by_2se=all(x$local_minus_other < -2*x$paired_mcse),
      max_diff=max(x$local_minus_other), max_diff_pool=x$other[which.max(x$local_minus_other)])))
  write.csv(allp, file.path(outdir, sprintf("%s_all_nine.csv", mode)), row.names=FALSE)
  print(aggregate(cbind(lower_than_all9, lower_than_all9_by_2se) ~ structure, allp, sum))
  options(width=200)
  print(sp[sp$measure=="rmse",], digits=7, row.names=FALSE)
}
