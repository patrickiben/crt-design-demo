#!/usr/bin/env Rscript
# Replay AF4 Table 4.4 at the original seeds and 1,500 replicates per cell.
# Rscript --vanilla bmc_reproduction/replay_af4_mixed.R OUTPUT_DIR [WORKERS] [GLOBAL_ROWS]
# GLOBAL_ROWS is optional, e.g. 25,52,289,316,402,429. The default is all 162 cells.
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) || length(args)>3L)
    stop("Supply an output directory, optionally a worker count and comma-separated original grid row numbers.")
file_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
stopifnot(length(file_arg)==1L)
script <- sub("^--file=","",file_arg)
if (!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
pkg <- dirname(dirname(normalizePath(script,mustWork=TRUE)))
out <- normalizePath(args[1],mustWork=FALSE)
workers <- if(length(args)>=2L) suppressWarnings(as.integer(args[2])) else 1L
available <- parallel::detectCores(logical=TRUE)
if(is.na(available)) available <- 1L
if (is.na(workers) || workers<1L || workers>available)
    stop("Choose a positive worker count within this machine's detected logical CPU count (",available,").")
if (.Platform$OS.type=="windows" && workers>1L) stop("Use one worker on Windows.")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
out <- normalizePath(out)
rows_dir <- file.path(out,"cells")
dir.create(rows_dir,showWarnings=FALSE)
if (!requireNamespace("digest",quietly=TRUE)) stop("Install the declared digest dependency.")
source_file <- "supporting/PROPOSED_icc_objectives_MAP.R"
ref_file <- "supporting/PROPOSED_icc_objectives_MAP.csv"
deps <- c(source_file,ref_file,"cache/ds_foundation.rds","cache/ds_results.rds")
hash <- function(f) digest::digest(file=f,algo="sha256")
versions <- c("lme4","Matrix","RcppEigen","minqa","nloptr")
id <- data.frame(input=c(deps,"R","platform","BLAS",versions),
                  identity=c(vapply(file.path(pkg,deps),hash,""),R.version.string,
                             R.version$platform,as.character(extSoftVersion()[["BLAS"]]),
                             vapply(versions,function(v) as.character(utils::packageVersion(v)),"")),
                  row.names=NULL)
idfile <- file.path(out,"run_identity.csv")
atomic_csv <- function(x,path) {
    scratch <- tempfile(tmpdir=dirname(path))
    on.exit(unlink(scratch),add=TRUE)
    write.csv(x,scratch,row.names=FALSE)
    if (!file.rename(scratch,path)) stop("Could not save ",path)
}
if (!file.exists(idfile)) {
    if(length(list.files(rows_dir)))stop("Found checkpoints without recorded input identity.")
    atomic_csv(id,idfile)
}
if (!identical(read.csv(idfile,stringsAsFactors=FALSE),id))
    stop("Input files or the R/lme4 environment changed. Use a fresh output directory.")

# The historical program assigns each seed on its full grid before dispatch.
# Activate its original data preparation, estimator functions, and seed assignment.
source_text <- readLines(file.path(pkg,source_file))
end <- grep("^grid\\$seed <- 880000 \\+ seq_len",source_text)
stopifnot(length(end)==1L)
Sys.setenv(CCR_CACHE=file.path(pkg,"cache"),CCR_OUT=tempdir(),NREP="1500",CCR_CORES=workers)
native <- new.env(parent=globalenv())
eval(parse(text=source_text[seq_len(end)]),native)
g <- native$grid
ref <- read.csv(file.path(pkg,ref_file),stringsAsFactors=FALSE)
stopifnot(nrow(ref)==nrow(g),ncol(ref)==21L,
          all(ref$pool==g$pool),all(ref$estimator==g$est),
          all(ref$delta==round(g$delta,4)),all(ref$c==g$c),
          all(ref$tau==round(g$tau,4)),all(g$seed==880000L+seq_len(nrow(g))))
wanted <- which(g$est=="adjusted"); stopifnot(length(wanted)==162L)
if(length(args)==3L) {
    parts <- strsplit(args[3],",",fixed=TRUE)[[1]]
    if (!length(parts) || !all(grepl("^[0-9]+$",parts))) stop("Invalid row number.")
    ix <- as.integer(parts)
    if (anyDuplicated(ix) || !all(ix%in%wanted)) stop("Select distinct exposure-adjusted global grid rows.")
    wanted <- sort(ix)
}

compare <- function(x,expected) {
    if(nrow(x)!=1L || !identical(names(x),names(expected))) return("<schema>")
    same <- function(a,b) {
        if(is.na(a) || is.na(b))return(is.na(a) && is.na(b))
        if(is.numeric(a) && is.numeric(b))return(isTRUE(a==b))
        identical(as.character(a),as.character(b))
    }
    names(expected)[!vapply(names(expected),function(k) same(x[[k]],expected[[k]]),TRUE)]
}
quarantine <- function(x,expected,i,where) {
    fields <- compare(x,expected)
    if (!length(fields))return(invisible(TRUE))
    dir <- file.path(out,"mismatches");dir.create(dir,showWarnings=FALSE)
    tag <- sprintf("row_%03d_%s",i,where)
    atomic_csv(x,file.path(dir,paste0(tag,"_observed.csv")))
    field_value <- function(df,f) {
        if (!f%in%names(df)) return("<absent>")
        paste(as.character(df[[f]]),collapse="|")
    }
    side_by_side <- data.frame(field=fields,
        expected=vapply(fields,function(f) field_value(expected,f),""),
        observed=vapply(fields,function(f) field_value(x,f),""),row.names=NULL)
    atomic_csv(side_by_side,file.path(dir,paste0(tag,"_differences.csv")))
    stop("Original grid row ",i," ",where," differs in ",paste(fields,collapse=", "),
         ". Observed values retained separately from verified results.")
}
run_one <- function(i) {
    path <- file.path(rows_dir,sprintf("row_%03d.csv",i))
    expected <- ref[i,,drop=FALSE]
    if (file.exists(path)) {
        x <- read.csv(path,stringsAsFactors=FALSE)
        if(length(compare(x,expected))) {
            # Preserve the rejected original file under mismatches, then retire
            # its verified-path name so it cannot be resumed as a valid row.
            dir.create(file.path(out,"mismatches"),showWarnings=FALSE)
            relocated <- file.path(out,"mismatches",sprintf("row_%03d_rejected_checkpoint.csv",i))
            if(!file.rename(path,relocated))stop("Could not quarantine invalid checkpoint ",path)
            quarantine(x,expected,i,"checkpoint")
        }
    } else {
        scenario <- g[i,,drop=FALSE]
        result <- with(scenario,native$cell(pool,est,delta,c,tau,1500L,seed))
        numeric_columns <- vapply(result,is.numeric,TRUE)
        result[numeric_columns] <- lapply(result[numeric_columns],round,4)
        quarantine(result,expected,i,"native")
        atomic_csv(result,path)
        quarantine(read.csv(path,stringsAsFactors=FALSE),expected,i,"written")
    }
    cat(sprintf("Verified row %d of original grid, seed %d, %s, c=%g, ICC=%g, delta=%g\n",
                i,g$seed[i],g$pool[i],g$c[i],expected$icc,g$delta[i]))
    data.frame(index=i,seed=g$seed[i],pool=g$pool[i],delta=g$delta[i],c=g$c[i],
               icc=expected$icc,replicates=1500L,fields=ncol(ref),checkpoint_sha256=hash(path))
}
# A disagreement in a single row will not prevent evidence collection for the
# other requested rows, including with a serial worker.
safe_run <- function(i) tryCatch(run_one(i),error=function(err) {
    message(conditionMessage(err)); list(failed=i)
})
results <- parallel::mclapply(wanted,safe_run,mc.cores=workers,mc.preschedule=FALSE,mc.set.seed=FALSE)
valid <- vapply(results,is.data.frame,TRUE)
if(!all(valid)) {
    # A previous success receipt that contains a newly rejected row is stale.
    # Preserve it as history together with the discrepancies.
    failed <- wanted[!valid]
    rejected_dir <- file.path(out,"mismatches");dir.create(rejected_dir,showWarnings=FALSE)
    receipts <- list.files(out,pattern="^verified_.*[.]csv$",full.names=TRUE)
    for(f in receipts) {
        old <- read.csv(f,stringsAsFactors=FALSE)
        if(any(old$index %in% failed)) {
            saved <- file.path(rejected_dir,paste0(basename(f),".superseded_",substr(hash(f),1,12)))
            if(!file.rename(f,saved))stop("Could not retire invalidated receipt ",f)
        }
    }
    stop("Failed original grid row(s): ",paste(failed,collapse=", "),
         ". Any numerical discrepancies are recorded in mismatches/.")
}
summary_name <- if(length(wanted)==162L) "verified_all_162.csv" else paste0("verified_rows_",paste(wanted,collapse="-"),".csv")
# Shorten output names for large explicitly selected subsets.
if(nchar(summary_name)>180) summary_name <- paste0("verified_subset_",substr(digest::digest(wanted),1,12),".csv")
atomic_csv(do.call(rbind,results),file.path(out,summary_name))
cat(sprintf("%d of 162 exposure-adjusted rows verified in this invocation; %d fields per row.\n",length(wanted),ncol(ref)))
