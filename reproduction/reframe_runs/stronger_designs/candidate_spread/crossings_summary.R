#!/usr/bin/env Rscript
# Claude (Opus 5.5), 5 December 2026.  Usage: Rscript --vanilla crossings_summary.R DIR PUBLISHED_GRID_DIR
# Applies the crossing rule of reframe_runs/stronger_designs/summarise_grid.R (lines 37-56 and 84-101) to each of
# the eight redrawn site candidate sets in DIR/crossing_batches.csv.gz (written by crossings_redraw.R).
# Where summarise_grid.R would stop (no switch, a backward switch, or more than one switch), this records the case.
# Writes DIR/crossings_by_catalog.csv, DIR/moderate_by_catalog.csv and DIR/crossings_summary.json.
args <- commandArgs(trailingOnly=TRUE); stopifnot(length(args)==2L)
dir <- args[1]; pub <- args[2]
z <- read.csv(file.path(dir,"crossing_batches.csv.gz"), stringsAsFactors=FALSE)
structures <- c("independent","shared10","shared50")
grid <- c(seq(0,.6,by=.025), .7,.8,.9,1)
batches <- 100L
z$g <- match(round(z$strength,4), round(grid,4))
clusters <- setdiff(unique(z$design), "local_search")
stopifnot(length(clusters)==9L, length(unique(z$catalog))==8L, !anyNA(z$g), all(is.finite(z$mse)), all(z$mse>0),
          nrow(z)==8L*3L*10L*29L*batches, all(table(z$catalog,z$structure,z$design,z$g)==batches),
          !anyDuplicated(z[c("catalog","structure","design","g","batch")]),
          all(z$seed == 77000000L + 100000L*z$catalog + 1000L*match(z$structure,structures) + z$batch))
nse <- function(x) sd(x)/sqrt(length(x))
critical <- function(family) qt(1-.05/(2*family),batches-1)
grid_family <- length(structures)*length(clusters)*length(grid)     # 783, as in summarise_grid.R
endpoint_family <- 66L                                                # as published (3 structures x 11 others x 2)
g35 <- match(.35, round(grid,4))
z <- z[order(z$catalog,z$structure,z$g,z$design,z$batch),]
cell <- split(z, list(z$catalog,z$structure,z$g,z$design), sep=":")
getcell <- function(k,s,g,d) { v <- cell[[paste(k,s,g,d,sep=":")]]; stopifnot(identical(v$batch,seq_len(batches))); v }
cr <- list(); md <- list()
for (k in sort(unique(z$catalog))) for (s in structures) {
  for (d in clusters) {
    v <- numeric(length(grid)); hi <- v; lo <- v
    for (g in seq_along(grid)) {
      dl <- getcell(k,s,g,"local_search")$mse - getcell(k,s,g,d)$mse
      v[g] <- mean(dl); w <- critical(grid_family)*nse(dl); lo[g] <- v[g]-w; hi[g] <- v[g]+w
    }
    sw <- which(v[-length(v)] < 0 & v[-1] >= 0); bw <- which(v[-length(v)] >= 0 & v[-1] < 0)
    status <- if (length(sw)==1L && length(bw)==0L) "one switch" else
              sprintf("INSPECT: %d forward, %d backward switches", length(sw), length(bw))
    est <- NA_real_; rl <- NA_real_; ru <- NA_real_
    if (length(sw) >= 1L) {
      i <- sw[1]; est <- grid[i]-v[i]*diff(grid[i+(0:1)])/diff(v[i+(0:1)])
      a <- grid[grid <= est & hi < 0]; b <- grid[grid >= est & lo > 0]
      rl <- if (length(a)) max(a) else NA_real_; ru <- if (length(b)) min(b) else NA_real_
    }
    cr[[length(cr)+1L]] <- data.frame(catalog=k, cand_seed=z$cand_seed[z$catalog==k][1], structure=s, cluster=d,
                                      interpolated=est, status=status, resolved_lower=rl, resolved_upper=ru)
  }
  loc <- getcell(k,s,g35,"local_search"); rl35 <- sqrt(mean(loc$mse))
  for (d in clusters) {
    alt <- getcell(k,s,g35,d); ra <- sqrt(mean(alt$mse))
    se <- nse(loc$mse/(2*rl35) - alt$mse/(2*ra)); gap <- rl35 - ra
    md[[length(md)+1L]] <- data.frame(catalog=k, structure=s, cluster=d, site_rmse=rl35, cluster_rmse=ra,
                                      site_minus_cluster=gap, paired_mcse=se,
                                      simultaneous_high=gap + critical(endpoint_family)*se,
                                      site_bias=mean(loc$bias), cluster_bias=mean(alt$bias))
  }
}
cr <- do.call(rbind, cr); md <- do.call(rbind, md)
write.csv(cr, file.path(dir,"crossings_by_catalog.csv"), row.names=FALSE)
write.csv(md, file.path(dir,"moderate_by_catalog.csv"), row.names=FALSE)
# published-catalog check: catalog 1 against the deposited crossings.csv
P <- read.csv(file.path(pub,"crossings.csv"), stringsAsFactors=FALSE)
c1 <- merge(cr[cr$catalog==1L, c("structure","cluster","interpolated")], P[c("structure","cluster","interpolated")],
            by=c("structure","cluster"), suffixes=c("_rerun","_published"))
cat("Catalog 1 (published candidate set, new outcome seeds) against the deposited crossings:\n")
cat(sprintf("  largest absolute difference %.4f; rerun range %.4f to %.4f; published range %.4f to %.4f\n",
            max(abs(c1$interpolated_rerun-c1$interpolated_published)), min(c1$interpolated_rerun),
            max(c1$interpolated_rerun), min(c1$interpolated_published), max(c1$interpolated_published)))
cat("\nStatus of the 216 catalog x structure x pool series:\n"); print(table(cr$status))
cat("\nInterpolated crossings by structure, all eight catalogs (one-switch series only):\n")
for (s in structures) {
  x <- cr[cr$structure==s & cr$status=="one switch",]
  cat(sprintf("  %-11s n=%3d  range %.4f to %.4f\n", s, nrow(x), min(x$interpolated), max(x$interpolated)))
}
x <- cr[cr$status=="one switch",]
cat(sprintf("  all         n=%3d  range %.4f to %.4f\n", nrow(x), min(x$interpolated), max(x$interpolated)))
cat("\nPer catalog, range over the 27 series:\n")
for (k in 1:8) { y <- cr[cr$catalog==k,]; cat(sprintf("  catalog %d (seed %8d): %.4f to %.4f; series not one-switch: %d\n",
  k, y$cand_seed[1], min(y$interpolated,na.rm=TRUE), max(y$interpolated,na.rm=TRUE), sum(y$status!="one switch"))) }
cat("\nAt c = 0.35: catalogs where the site's RMSE point estimate is below all nine cluster pools:\n")
for (s in structures) {
  y <- md[md$structure==s,]
  allbelow <- tapply(y$site_minus_cluster < 0, y$catalog, all)
  worst <- tapply(y$site_minus_cluster/y$paired_mcse, y$catalog, max)
  cat(sprintf("  %-11s %d of 8; catalogs failing: %s; largest (site - cluster)/MCSE per catalog: %s\n", s, sum(allbelow),
              paste(names(allbelow)[!allbelow], collapse=",") , paste(sprintf("%.2f", worst), collapse=" ")))
}
writeLines(jsonlite::toJSON(list(
  rows=nrow(z), series=nrow(cr), status=as.list(table(cr$status)),
  range_by_structure=lapply(setNames(structures,structures), function(s) {
    x <- cr[cr$structure==s & cr$status=="one switch",]; c(min=min(x$interpolated), max=max(x$interpolated), n=nrow(x)) }),
  range_all=c(min=min(x$interpolated), max=max(x$interpolated)),
  catalog1_vs_published_max_abs=max(abs(c1$interpolated_rerun-c1$interpolated_published))),
  auto_unbox=TRUE, digits=NA, pretty=TRUE), file.path(dir,"crossings_summary.json"))
cat("\nwritten: crossings_by_catalog.csv, moderate_by_catalog.csv, crossings_summary.json\n")
