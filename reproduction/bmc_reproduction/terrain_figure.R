# Re-render the archival 110-site illustration from the frozen survey and terrain display grid.
# Its data, including clipped heights, were saved by the historical Plotly producer.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
pkg <- normalizePath(args[1]); OUT <- normalizePath(args[2]); script <- readLines(file.path(pkg, 'supporting/PROPOSED_map_vignette_3D.R'))
section <- function(start, end) {
    i <- which(startsWith(script, start)); j <- which(startsWith(script, end))
    stopifnot(length(i) == 1L, length(j) == 1L, j > i)
    script[i:(j - 1L)]
}
# Use the historical producer's original equations and renderer verbatim.
pr <- as.data.frame(readRDS(file.path(pkg, 'cache/map_pr_uganda.rds')))
pr$prev <- pr$positive / pr$examined
eval(parse(text = section('pr <- pr[is.finite', '## 3. elevation')))
frozen <- jsonlite::fromJSON(file.path(pkg, 'bmc_reproduction/terrain_display_grid.json'), simplifyVector = FALSE)
surface <- frozen$surface; markers <- frozen$markers; xs <- unlist(surface$x); ys_asc <- unlist(surface$y)
em2 <- do.call(rbind, lapply(surface$z, unlist)); zoff <- 130
stopifnot(n == 110L, all(dim(em2) == c(length(ys_asc), length(xs))),
          max(abs(v$lon - unlist(markers$x))) < 1e-10,
          max(abs(v$lat - unlist(markers$y))) < 1e-10,
          max(abs(v$NETn - unlist(markers$net))) < 1e-10)
v$elev <- unlist(markers$z) - zoff
eval(parse(text = section('zmat <- t(em2)', 'render_static(function(f) pdf')))
cat(sprintf('Frozen terrain %d by %d, %d recomputed survey locations and net fluxes.\n', nrow(em2), ncol(em2), n))
