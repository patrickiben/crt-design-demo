#!/usr/bin/env Rscript
# Run in reframe_runs/seed_stability, index 1..8. Each output is a fresh scoring run.
args <- commandArgs(TRUE)
i <- as.integer(args[1])
stopifnot(i %in% 1:8)
out <- normalizePath(".", mustWork=TRUE)
dir.create(file.path(out,"catalogues"), showWarnings=FALSE)
pkg <- normalizePath("../..")
work <- tempfile("catalogue");dir.create(work)
on.exit(unlink(work,recursive=TRUE))
for (f in c("map_pr_uganda.rds","map_elev.rds")) stopifnot(file.copy(file.path(pkg,"cache",f),work))
Sys.setenv(CCR_CACHE=work,CCR_OUT=work,CCR_FIGS=work,NNULL="1000",NSPLIT="50",VECLIB_MAXIMUM_THREADS="1")
e <- new.env(parent=globalenv())
src <- readLines(file.path(pkg,"supporting","PROPOSED_design_selection_MAP.R"))
end <- which(startsWith(src,"# ---------------- 8. DEDUP"))
stopifnot(length(end)==1L,sum(src=="set.seed(20260614)")==1L)
src[src=="set.seed(20260614)"] <- sprintf("set.seed(%dL)",620000L+i)
eval(parse(text=src[seq_len(end-1L)]),e)
obj <- with(e,list(index=i,seed=620000L+i,foundation=list(gd=gd),full=results_full,
                  clusterings=clusterings,means=naive_means,sds=naive_sds,
                  metric_weights=wmet,balance_weights=wbal,nnull=nrow(null_mat)))
stopifnot(obj$nnull==1000L,nrow(obj$foundation$gd)==57L,nrow(obj$full)>=40L)
saveRDS(obj,file.path(out,"catalogues",sprintf("seed_%02d.rds",i)))
print(table(obj$full$method,obj$full$k_value))
