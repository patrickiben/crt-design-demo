#!/usr/bin/env Rscript
# From the checkout root: Rscript --vanilla bmc_reproduction/rebuild_design.R .
# The original producer uses numeric cluster labels as indices for seeded draws.
# Preserve the historical numbering after independently refitting the partitions.
# The labels were saved before null-standardization, scoring or ranking.
argv <- commandArgs(trailingOnly=TRUE)
if (length(argv) != 1L) stop("Supply the reviewer checkout root.")
root <- normalizePath(argv[1])
labels <- read.csv(file.path(root,"bmc_reproduction","cluster_labels.csv"))
source_file <- file.path(root,"supporting","PROPOSED_design_selection_MAP.R")
expressions <- parse(source_file)
engine <- new.env(parent=globalenv())

align_memberships <- function(configurations, label_table) {
    required <- c("method","k","site","cluster")
    stopifnot(identical(names(label_table), required), !anyNA(label_table),
              !anyDuplicated(label_table[c("method","k","site")]))
    observed_keys <- vapply(configurations,function(x) paste(x$method,x$k),character(1))
    declared_keys <- unique(paste(label_table$method,label_table$k))
    stopifnot(!anyDuplicated(observed_keys), setequal(declared_keys, observed_keys))
    lapply(configurations, function(cfg) {
        rows <- label_table[label_table$method==cfg$method & label_table$k==cfg$k,]
        rows <- rows[order(rows$site),]
        actual <- as.integer(cfg$cl)
        reference <- rows$cluster
        stopifnot(identical(rows$site,seq_along(actual)),
                  identical(sort(unique(actual)),seq_len(cfg$k)),
                  identical(sort(unique(reference)),seq_len(cfg$k)))
        # A permutation is allowed only if every pair of sites has the same
        # within-cluster membership, and labels stay within the two strata.
        conversion <- reference[match(seq_len(cfg$k),actual)]
        if (anyDuplicated(conversion) || !identical(reference,conversion[actual]) ||
            !setequal(conversion[cfg$s1],cfg$s1) || !setequal(conversion[cfg$s3],cfg$s3)) {
            stop("Physical cluster membership differs for ",cfg$method," K=",cfg$k)
        }
        cat("Verified historical membership:",cfg$method,"K=",cfg$k,
            "; sites receiving their historical cluster number:",sum(actual!=reference),"\n")
        cfg$cl <- conversion[actual]
        cfg
    })
}
# At this expression the original producer has finished generating all
# partitions and has yet to sample a null assignment or score a candidate.
checkpoint <- which(vapply(expressions,function(e)
    is.call(e) && identical(e[[1L]],as.name("cat")) && length(e)>1L &&
    is.call(e[[2L]]) && identical(e[[2L]][[1L]],as.name("sprintf")) &&
    startsWith(as.character(e[[2L]][[2L]])[1L],"valid configs:"),logical(1)))
stopifnot(length(checkpoint)==1L)
for (i in seq_along(expressions)) {
    eval(expressions[[i]],envir=engine)
    if (i==checkpoint) engine$clusterings <- align_memberships(engine$clusterings,labels)
}
