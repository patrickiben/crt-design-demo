#!/usr/bin/env Rscript
# Verify completed replay_af4_mixed.R results without fitting models.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Usage: verify_af4_mixed.R RUN_DIRECTORY NEW_REPORT_DIRECTORY")
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
if (!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
root <- dirname(dirname(normalizePath(script,mustWork=TRUE)))
archived <- identical(args[1],"--archived-linux")
if (!archived) run <- normalizePath(args[1])
if (file.exists(args[2])) stop("Choose a new report directory.")
if (!dir.create(args[2],recursive=TRUE)) stop("Cannot create the report directory.")
report <- normalizePath(args[2])
result <- function(name) file.path(report,name)
read <- function(f) read.csv(f,stringsAsFactors=FALSE,check.names=FALSE)
save_csv <- function(x,name) write.csv(x,result(name),row.names=FALSE,na="")
sha <- function(f) digest::digest(file=f,algo="sha256")
inputs <- c("supporting/PROPOSED_icc_objectives_MAP.R","supporting/PROPOSED_icc_objectives_MAP.csv",
            "cache/ds_foundation.rds","cache/ds_results.rds")
numbers <- "reframe_runs/additional_files_numbers"
producer <- file.path(numbers,"af4_numbers.R")
table <- file.path(numbers,"out","af4_table_4_4.tex")
prose <- file.path(numbers,"out","af4_numbers_output.txt")
manuscript <- "manuscript_BMC/additional_files/AF4_robustness.tex"
archive <- "bmc_reproduction/af4_linux_results.csv"
required <- c(inputs,producer,table,prose,if (archived) archive)
manifest <- jsonlite::fromJSON(file.path(root,"bmc_reproduction/reference_sha256.json"))
hashes <- setNames(vapply(file.path(root,required),sha,""),required)
if (!all(required %in% names(manifest)) || !all(hashes==unlist(manifest[required])))
    stop("One or more analysis inputs, the numeric producer, or the frozen outputs differ from the release manifest.")
ref <- read(file.path(root,inputs[2]))
wanted <- which(ref$estimator=="adjusted")
stopifnot(nrow(ref)==486L,ncol(ref)==21L,length(wanted)==162L)
save_csv(data.frame(file=c(required,manuscript),sha256=c(hashes,sha(file.path(root,manuscript)))),"sources.csv")

if (archived) {
    a <- read(file.path(root,archive))
    if (!identical(names(a),c("original_grid_row","seed","replicates","cell_file_sha256",names(ref))) ||
        anyDuplicated(a$original_grid_row) || !setequal(a$original_grid_row,wanted))
        stop("Invalid archived Linux field schema or grid indices.")
    a <- a[match(wanted,a$original_grid_row),]
    stopifnot(all(a$seed==880000L+wanted),all(a$replicates==1500L))
    value <- a[names(ref)]
    # Reconstruct the native one-row CSV serialization and verify each original digest.
    row_hash <- function(i) {
        f <- tempfile(); on.exit(unlink(f),add=TRUE)
        con <- file(f,open="wb")
        tryCatch(write.csv(value[i,,drop=FALSE],con,row.names=FALSE,eol="\n"),finally=close(con))
        sha(f)
    }
    row_hashes <- vapply(seq_along(wanted),row_hash,"")
    if (!all(row_hashes==a$cell_file_sha256)) stop("Archived Linux row differs from the original cell hash.")
    labels <- rep(basename(archive),length(wanted))
} else {
    idfile <- file.path(run,"run_identity.csv")
    identity <- read(idfile)
    features <- c(inputs,"R","platform","BLAS","lme4","Matrix","RcppEigen","minqa","nloptr")
    if (!identical(names(identity),c("input","identity")) || anyDuplicated(identity$input) ||
        !setequal(identity$input,features) || anyNA(identity$identity) || any(!nzchar(identity$identity)) ||
        !all(identity$identity[match(inputs,identity$input)]==hashes[inputs]))
        stop("Replay input identity is missing or inconsistent with the release.")
    save_csv(identity,"run_identity.csv")
    files <- c(list.files(file.path(run,"cells"),"^row_[0-9]+[.]csv$",full.names=TRUE),
               list.files(file.path(run,"mismatches"),"^row_[0-9]+_native_observed[.]csv$",full.names=TRUE))
    ids <- as.integer(sub("^row_([0-9]+).*","\\1",basename(files)))
    if (anyDuplicated(ids) || !setequal(ids,wanted))
        stop("Require exactly one verified or native-observed record for every original adjusted grid row. Missing: ",
             paste(setdiff(wanted,ids),collapse=","),". Unexpected: ",paste(setdiff(ids,wanted),collapse=","),
             ". Duplicate: ",paste(unique(ids[duplicated(ids)]),collapse=","))
    files <- files[match(wanted,ids)]
    rows <- lapply(files,read)
    valid <- vapply(rows,function(x) nrow(x)==1L && identical(names(x),names(ref)),TRUE)
    if (!all(valid)) stop("Invalid record schema at grid row(s) ",paste(wanted[!valid],collapse=","))
    value <- do.call(rbind,rows)
    is_native_mismatch <- endsWith(files,"_native_observed.csv")
    row_hashes <- vapply(files,sha,""); labels <- basename(files)
}
different <- function(a,b) (is.na(a)!=is.na(b)) | (!is.na(a) & !is.na(b) & a!=b)
field_diffs <- lapply(names(ref),function(k) {
    expected <- ref[[k]][wanted]; observed <- value[[k]]
    j <- which(different(expected,observed))
    data.frame(grid_row=wanted[j],field=rep(k,length(j)),reference=as.character(expected[j]),
               observed=as.character(observed[j]),absolute_difference=if(is.numeric(expected))
                   abs(expected[j]-observed[j]) else rep(NA_real_,length(j)))
})
diffs <- do.call(rbind,field_diffs)
save_csv(diffs,"raw_differences.csv")
count <- tabulate(match(diffs$grid_row,wanted),nbins=length(wanted))
keys <- c("pool","estimator","delta","c","tau","icc")
if (any(diffs$field %in% keys)) stop("Grid coordinates disagree with original IDs. See raw_differences.csv.")
if (!archived && any((count>0L)!=is_native_mismatch))
    stop("Verified and explicitly retained native-mismatch paths disagree with the raw comparison. See raw_differences.csv.")
save_csv(data.frame(grid_row=wanted,seed=880000L+wanted,row_file=labels,
                    sha256=row_hashes,raw_differences=count),"row_index.csv")

# Evaluate the release's unchanged helper definitions, Table 4.4 block, and writer.
# The data reader in this environment supplies only the 162 observed rows.
lines <- readLines(file.path(root,producer))
loc <- function(p) { i <- grep(p,lines); stopifnot(length(i)==1L); i }
helpers <- lines[loc("^f3 <-"): (loc("^TL <- rd")-1L)]
block <- lines[loc("^ic <- rs"): (loc("^# ---- Table 4.5:")-1L)]
emit <- function() {
    tmp <- tempfile(); dir.create(file.path(tmp,"additional_files_numbers/out"),recursive=TRUE)
    previous <- setwd(tmp); on.exit({setwd(previous); unlink(tmp,recursive=TRUE)},add=TRUE)
    env <- new.env(parent=baseenv())
    env$rs <- function(f) { stopifnot(identical(f,basename(inputs[2]))); value }
    eval(parse(text=helpers),env)
    emitted <- capture.output(eval(parse(text=block),env))
    if (!file.copy("additional_files_numbers/out/af4_table_4_4.tex",result("af4_table_4_4.tex"))) stop("Could not save regenerated table.")
    grep("^Table 4[.]4 text:",emitted,value=TRUE)
}
observed_prose <- emit()
expected_prose <- grep("^Table 4[.]4 text:",readLines(file.path(root,prose)),value=TRUE)
stopifnot(length(expected_prose)==1L,length(observed_prose)==1L)
writeLines(observed_prose,result("producer_prose.txt"))
expected_rows <- readLines(file.path(root,table))
actual_rows <- readLines(result("af4_table_4_4.tex"))
stopifnot(length(expected_rows)==10L,length(actual_rows)==10L)
save_csv(data.frame(row=0:9,expected=expected_rows,observed=actual_rows,
                    equal=expected_rows==actual_rows),"printed_table_comparison.csv")

# Six intervals in the supplementary narrative (three-decimal manuscript precision).
effect <- value$delta!=0; elevated <- value$icc>0
ranges <- list(coverage_at_zero_ICC=c(value$cover_binom[!elevated & effect],value$cover_glmm[!elevated & effect]),
               binomial_coverage=value$cover_binom[elevated & effect],
               binomial_rejection=value$reject_binom[elevated & !effect],
               GLMM_coverage=value$cover_glmm[elevated & effect],
               GLMM_rejection=value$reject_glmm[elevated & !effect],
               GLMM_rejection_at_zero_contamination=value$reject_glmm[elevated & !effect & value$c==0])
paragraph <- grep("^With no between-cluster variance, both forms",readLines(file.path(root,manuscript)),value=TRUE)
stopifnot(length(paragraph)==1L)
printed <- regmatches(paragraph,gregexpr("[0-9]+[.][0-9]+ to [0-9]+[.][0-9]+",paragraph))[[1]]
stopifnot(length(printed)==length(ranges))
observed <- vapply(ranges,function(x) paste(sprintf("%.3f",range(x)),collapse=" to "),"")
save_csv(data.frame(measure=names(ranges),manuscript=printed,observed=observed,equal=observed==printed),
         "manuscript_ranges.csv")
verdict <- data.frame(cells=length(wanted),fields_checked=length(wanted)*ncol(ref),
    raw_differing_rows=sum(count>0L),raw_differing_fields=nrow(diffs),raw_equal=nrow(diffs)==0L,
    differing_fit_counts=sum(diffs$field %in% c("n_binom","n_glmm","n_cl")),
    table_equal=identical(actual_rows,expected_rows),differing_table_rows=sum(actual_rows[-1]!=expected_rows[-1]),
    producer_prose_equal=identical(observed_prose,expected_prose),manuscript_ranges_equal=all(printed==observed))
save_csv(verdict,"verdict.csv")
print(verdict,row.names=FALSE)
# Distinguish published disagreement (1) from raw-only disagreement (2).
if (!all(verdict$table_equal,verdict$producer_prose_equal,verdict$manuscript_ranges_equal)) quit(status=1L)
if (!verdict$raw_equal) quit(status=2L)
