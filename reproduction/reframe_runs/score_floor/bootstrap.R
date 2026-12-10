args <- commandArgs(trailingOnly=TRUE)
P <- normalizePath(args[1]); O <- normalizePath(args[2]); tmp <- tempfile('design-dim-'); dir.create(tmp)
cache <- file.path(tmp,'cache');dir.create(cache)
source_file <- file.path(P,'supporting','PROPOSED_design_selection_MAP.R')
source_text <- readLines(source_file)
stopifnot(file.copy(file.path(P,'cache',c('map_pr_uganda.rds','map_elev.rds')),cache))
Sys.setenv(CCR_CACHE=cache, CCR_OUT=tmp, CCR_FIGS=tmp, CCR_PG_SPACE='km')
end <- grep('^# -+ 5\\. NAIVE NULL',source_text)
stopifnot(length(end)==1)
eval(parse(text=source_text[seq_len(end-1)]),envir=globalenv())
panel <- readRDS(file.path(P,'cache','ds_results.rds'))
labels <- read.csv(file.path(P,'bmc_reproduction','cluster_labels.csv'))
# Cluster IDs index both the partition splits and cluster bootstrap draws. Accept only a
# within-stratum renumbering of the identical physical partition, as in the base replay.
actual_keys <- vapply(clusterings,function(cfg) paste(cfg$method,cfg$k),character(1))
stopifnot(setequal(actual_keys, unique(paste(labels$method,labels$k))))
clusterings <- lapply(clusterings,function(cfg) {
  ref <- labels[labels$method==cfg$method & labels$k==cfg$k,]
  ref <- ref[order(ref$site),]
  stopifnot(identical(ref$site,seq_along(cfg$cl)))
  id_map <- ref$cluster[match(seq_len(cfg$k),cfg$cl)]
  stopifnot(!anyDuplicated(id_map),identical(ref$cluster,id_map[cfg$cl]),
            setequal(id_map[cfg$s1],cfg$s1),setequal(id_map[cfg$s3],cfg$s3))
  cfg$cl <- ref$cluster
  cfg
})
keyrow <- function(i){
  cfg <- subset(labels,method==panel$method[i]&k==panel$k_value[i])
  stopifnot(identical(cfg$site,seq_len(n)))
  tr <- as.integer(strsplit(panel$scheme_sig[i],'_',fixed=TRUE)[[1]])
  build_df(cfg$cluster,unique(cfg$cluster[tr]))
}
leader <- which.max(panel$composite_score)
df <- keyrow(leader)
stopifnot(identical(paste(sort(df$village_code[df$arm=='Treatment']),collapse='_'),panel$scheme_sig[leader]))
