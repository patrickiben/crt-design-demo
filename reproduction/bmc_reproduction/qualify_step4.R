# Compare the input/RNG path and retained estimators against the intact original at each replicate of a full native cell.
args <- commandArgs(TRUE);stopifnot(length(args)>=2L)
pkg <- normalizePath(args[1]);source(file.path(pkg,'bmc_reproduction/published_step4.R'))
seed <- as.integer(args[2]); nrep <- if (length(args)>2L) as.integer(args[3]) else 1500L
stopifnot(nrep>0L)
settings <- tempfile('step4-qualification-');dir.create(settings)
structure <- if (length(args)>=4L) match.arg(args[4],c('independent','10km','50km')) else 'independent'
spatial <- structure!='independent'
Sys.setenv(CCR_CACHE=file.path(pkg,'cache'),CCR_OUT=settings,CCR_VARSTRUCT=if(spatial)'spatial' else 'site',
           CCR_CELLS=if(spatial)'spatial' else 'ladder', CCR_RANGE_KM=if(spatial)sub('km','',structure) else '10',
           CCR_CORES='1',NREP=as.character(nrep))
trace <- function(omit) {
  e <- step4_engine(pkg,omit_glmm=omit,setup_only=TRUE)
  scenario <- e$grid[e$grid$seed==seed,];stopifnot(nrow(scenario)==1L)
  original_sim <- e$simulate_outcomes;original_fit <- e$estimate3
  steps <- vector('list',nrep);estimates <- vector('list',nrep);index <- 0L
  e$simulate_outcomes <- function(a,cl,delta,cstrength,tau) {
    index <<- index+1L
    state <- .GlobalEnv$.Random.seed
    x <- original_sim(a,cl,delta,cstrength,tau)
    steps[[index]] <<- digest::digest(list(a,cl,state,x,.GlobalEnv$.Random.seed),algo='sha256')
    x
  }
  e$estimate3 <- function(...) {
    fitted <- original_fit(...)
    estimates[[index]] <<- digest::digest(list(fitted[c(1:4,9:16)],.GlobalEnv$.Random.seed),algo='sha256')
    fitted
  }
  result <- with(scenario,e$cell(pool,est,delta,c,tau,nrep,seed))
  stopifnot(index==nrep,all(lengths(steps)==1L),all(lengths(estimates)==1L))
  list(simulation=steps,retained_fit_rng=estimates,result=result[!grepl('_glmm$',names(result))])
}
a <- trace(FALSE);b <- trace(TRUE)
stopifnot(identical(a,b))
cat(sprintf('MATCH %s, seed %d, %d/%d per-replicate assignments, cluster labels, RNG state before/after generator, outcomes/exposures, retained binomial, two-stage and ANCOVA outputs, post-fit RNG states, and final retained statistics.\n',structure,seed,nrep,nrep))
