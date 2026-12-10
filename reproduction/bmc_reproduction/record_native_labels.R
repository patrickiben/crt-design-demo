options(warn=1)
arguments <- commandArgs(trailingOnly=TRUE)
pkg <- normalizePath(arguments[1])
audit <- normalizePath(arguments[2])
scratch <- tempfile("bmc-engine-stage-")
dir.create(scratch)
dir.create(file.path(scratch,"cache"))
dir.create(file.path(scratch,"out"))
stopifnot(file.copy(file.path(pkg,"cache",c("map_pr_uganda.rds","map_elev.rds")),file.path(scratch,"cache")))
Sys.setenv(CCR_OUT=file.path(scratch,"out"),CCR_FIGS=file.path(scratch,"out"),CCR_CACHE=file.path(scratch,"cache"))
source_file <- file.path(pkg,"supporting/PROPOSED_design_selection_MAP.R")
expressions <- parse(source_file,keep.source=TRUE)
references <- attr(expressions,"srcref")
records <- list()
for (i in seq_along(expressions)) {
  last <- as.integer(references[[i]])[3]
  if (last>222L) break
  eval(expressions[[i]], envir=.GlobalEnv)
  if (last %in% c(24L,28L,34L,61L,79L,95L,119L,214L,221L)) {
    records[[paste0("after_",last)]] <- .Random.seed
  }
}
p <- do.call(rbind, lapply(clusterings, function(x) {
  data.frame(method=x$method, k=x$k, site=seq_along(x$cl), cluster=x$cl)
}))
write.csv(p,file.path(audit,"cluster_labels.csv"),row.names=FALSE)
saveRDS(records,file.path(audit,"stage_seeds.rds"),version=2)
saveRDS(list(wbal=wbal,geo=geo_3d,areas=gd$areakm2),file.path(audit,"geometry.rds"),version=2)
