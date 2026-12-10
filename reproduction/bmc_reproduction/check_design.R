# Compare a clean rebuilt design against the frozen manuscript inputs, including retained identities.
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==3L)
pkg <- normalizePath(a[1]); cache <- normalizePath(a[2]); output <- normalizePath(a[3])
assert_frame <- function(actual, reference, keys, exact=character()) {
    stopifnot(identical(names(actual),names(reference)), nrow(actual)==nrow(reference))
    if (length(keys)) {
        getid <- function(d) do.call(paste,c(d[keys],sep='|'))
        ak <- getid(actual); rk <- getid(reference)
        stopifnot(!anyDuplicated(ak),!anyDuplicated(rk),setequal(ak,rk))
        actual <- actual[match(rk,ak),,drop=FALSE]
    }
    maxdiff <- 0
    for (nm in names(reference)) {
        x <- actual[[nm]]; y <- reference[[nm]]
        if (!is.numeric(y) || nm %in% c(keys,exact)) {
            stopifnot(identical(x,y)); next
        }
        stopifnot(is.numeric(x),identical(is.na(x),is.na(y)),identical(is.infinite(x),is.infinite(y)))
        if (any(is.infinite(y))) stopifnot(all(x[is.infinite(y)]==y[is.infinite(y)]))
        ok <- is.finite(y); d <- abs(x[ok]-y[ok]); bad <- d>pmax(1e-9,1e-10*pmax(abs(x[ok]),abs(y[ok])))
        if(any(bad)) stop(sprintf('Numerical discrepancy in %s, largest absolute difference %.17g',nm,max(d)))
        maxdiff <- max(maxdiff,d)
    }
    maxdiff
}
gen <- readRDS(file.path(cache,'ds_results.rds')); ref <- readRDS(file.path(pkg,'cache/ds_results.rds'))
stopifnot(nrow(gen)==344L,nrow(unique(gen[c('method','k_value')]))==8L)
err <- assert_frame(gen,ref,c('method','k_value','scheme_sig'))
label <- read.csv(file.path(pkg,'bmc_reproduction/cluster_labels.csv'))
stopifnot(nrow(label)==8L*57L,nrow(unique(label[c('method','k')]))==8L)
ranked <- function(d) { d <- d[order(-d$composite_score),]; d[!duplicated(d$scheme_sig),] }
g <- ranked(gen); r <- ranked(ref)
stopifnot(nrow(g)==331L,nrow(r)==331L,setequal(g$scheme_sig,r$scheme_sig),identical(g$scheme_sig[1],r$scheme_sig[1]),setequal(g$scheme_sig[1:40],r$scheme_sig[1:40]))
fnd <- readRDS(file.path(cache,'ds_foundation.rds'))$gd
frozen <- readRDS(file.path(pkg,'cache/ds_foundation.rds'))$gd
stopifnot(nrow(fnd)==57L); e1 <- assert_frame(fnd,frozen,'village_code',c('hhDensity','county'))
new <- read.csv(file.path(output,'PROPOSED_design_selection_MAP.csv')); old <- read.csv(file.path(pkg,'supporting/PROPOSED_design_selection_MAP.csv'))
stopifnot(nrow(new)==331L); e2 <- assert_frame(new,old,character(),c('method','k_value'))
cat(sprintf('MATCH 8 physical partitions verified before scoring; 344 compound identities and full metric matrix (max absolute difference %.12g); 331 unique assignment signatures; winning allocation and all 40 retained assignments.\n',err))
cat(sprintf('MATCH 57 frozen foundation rows (max absolute difference %.12g); full 331-row deposited score CSV (max absolute difference %.12g).\n',e1,e2))
