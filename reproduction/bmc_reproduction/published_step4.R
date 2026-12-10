# Execute the frozen Step 4 producer, with the optional GLMM computation omitted for published-primary only.
# The generator and the two-stage, ANCOVA and binomial paths are the original parsed expressions.
step4_engine <- function(root, omit_glmm=TRUE, setup_only=FALSE) {
  source <- file.path(root,'reframe_runs/step4/icc_objectives_step4.R')
  stopifnot(digest::digest(file=source,algo='sha256')=='2b8fb2d14e362086f75b6d4d8721386b25fb25f1578cbde2cb3135f77660000b')
  ex <- parse(source,keep.source=FALSE)
  assigns <- function(expr,name) is.call(expr) && identical(expr[[1]],as.name('<-')) && identical(expr[[2]],as.name(name))
  estimator <- which(vapply(ex,assigns,logical(1),'estimate3'))
  run <- which(vapply(ex,assigns,logical(1),'res'))
  stopifnot(length(estimator)==1L,length(run)==1L,identical(ex[[run]][[3]][[1]],as.name('mclapply')))
  statements <- ex[[estimator]][[3]][[3]]
  gm <- which(vapply(as.list(statements),assigns,logical(1),'gm'))
  stopifnot(length(gm)==1L)
  fragment <- paste(deparse(statements[[gm]],width.cutoff=500L),collapse='\n')
  stopifnot(digest::digest(fragment,algo='sha256',serialize=FALSE)=='fef8069a4b2f57a5f820f66ec16db66d976ed140745e3691ee6a738c07688343')
  if (omit_glmm) ex[[estimator]][[3]][[3]][[gm]] <- quote(gm <- NULL)
  e <- new.env(parent=globalenv());selected <- if (setup_only) seq_len(run-1L) else seq_along(ex)
  for(i in selected) eval(ex[[i]],e)
  invisible(e)
}
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE);stopifnot(length(args)==1L)
  step4_engine(normalizePath(args[1]))
}
