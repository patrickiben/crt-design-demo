# Run from package root. Rscript --vanilla reframe_runs/score_floor/outcomes.R pilot /path/to/existing/output
# Rscript --vanilla reframe_runs/score_floor/outcomes.R production /path/to/existing/output [pairs/batch] [batches] [workers]
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=2,dir.exists(args[2]))
mode <- match.arg(args[1],c('pilot','production')); dest <- normalizePath(args[2])
getarg <- function(i,d) if(length(args)>=i) as.integer(args[i]) else d
B <- getarg(3,if(mode=='pilot') 50L else 1000L)
J <- getarg(4,if(mode=='pilot') 4L else 200L)
workers <- getarg(5,if(mode=='pilot') 1L else 3L)
stopifnot(B>=2,J>=3,workers>=1)
pkg <- normalizePath('.')
setwd(file.path(pkg,'reframe_runs/crossover_check'))
Sys.setenv(CCR_CACHE=file.path(pkg,'cache'),CCR_OUT=tempdir(),CCR_VARSTRUCT='site',CCR_RANGE_KM='10',VECLIB_MAXIMUM_THREADS=1)
Rcpp::sourceCpp('direct.cpp')
# Reuse the qualified crossover setup, candidate reconstruction and algebraic ANCOVA weights.
native <- readLines('run.R'); env <- environment()
block <- function(from,to) {
  i <- which(startsWith(native,from)); j <- which(startsWith(native,to))
  stopifnot(length(i)==1L,length(j)==1L,i<j)
  eval(parse(text=native[i:(j-1L)]),env)
}
block('setup <- function','pool <- c(list')
block('n_orig <- as.integer','structures <- c(')
fields <- c('independent','shared10','shared50')
covs <- list(diag(n),.5*(diag(n)+exp(-C$D/10)+diag(1e-10,n)),.5*(diag(n)+exp(-C$D/50)+diag(1e-10,n)))
roots <- lapply(covs,function(x) sigma*t(chol(x)))
for(i in seq_along(roots)) stopifnot(max(abs(tcrossprod(roots[[i]])-sigma^2*covs[[i]]))<1e-12)

bundle <- file.path(pkg,'reframe_runs/score_floor')
p <- read.csv(file.path(bundle,'pool_membership.csv'),stringsAsFactors=FALSE)
labs <- read.csv(file.path(pkg,'bmc_reproduction/cluster_labels.csv'))
orig <- p[p$pool=='deposited',]; alt <- p[p$pool=='no_weight_sum_floor',]
stopifnot(nrow(orig)==40,nrow(alt)==40,identical(orig$rank,seq_len(40)),identical(alt$rank,seq_len(40)))
for(x in list(orig,alt)) {
  z <- C$rf_full[x$candidate,]
  stopifnot(identical(x$treated_site_signature,z$scheme_sig),identical(x$method,z$method),all(x$K==z$k_value))
}
stopifnot(identical(orig$treated_site_signature,C$rf$scheme_sig[C$FULL]),identical(orig$method,C$rf$method[C$FULL]),
          all(orig$K==C$rf$k_value[C$FULL]),length(intersect(orig$treated_site_signature,alt$treated_site_signature))==31)
k <- function(x) paste(x$method,x$K,x$treated_site_signature,sep=':')
origkeys <- k(orig);altkeys <- k(alt);common <- intersect(origkeys,altkeys)
# Join each candidate to physical membership in its own partition, including any duplicate scheme.
rows <- rbind(orig,alt[!(altkeys %in% origkeys),]); keys <- k(rows)
stopifnot(!anyDuplicated(keys))
new_ids <- matrix(NA_integer_,n,nrow(rows))
for(j in seq_len(nrow(rows))) {
  x <- rows[j,]; curr <- labs[labs$method==x$method & labs$k==x$K,]
  curr <- curr[order(curr$site),]; cl <- curr$cluster
  a <- as.numeric(seq_len(n)%in%as.integer(strsplit(x$treated_site_signature,'_',fixed=TRUE)[[1]]))
  stopifnot(identical(curr$site,seq_len(n)),length(unique(cl))==x$K,
    all(tapply(a,cl,function(y) length(unique(y)))==1L),all(tapply(v$strat,cl,function(y) length(unique(y)))==1L))
  f <- function(t) as.vector(tapply(t,cl,mean))
  str <- factor(f(v$strat)); ar <- f(a); cb <- f(b)
  stopifnot(all(tapply(ar,str,function(y) length(unique(y)))==2L))
  r <- qr.resid(qr(model.matrix(~str+cb)),ar)
  w <- (r/sum(r^2)/tabulate(cl))[cl]
  ii <- match(x$treated_site_signature,C$rf$scheme_sig)
  if(j<=40) stopifnot(max(abs(w-weights[,ncol(S$A)+ii]))<1e-12,all(a==C$A_ds[,ii]))
  arm <- cbind(arm,a);weights <- cbind(weights,w);new_ids[,j] <- cl
}
ix <- function(keys_wanted) ncol(S$A)+ncol(C$A_ds)+match(keys_wanted,keys)
pool <- list(SR=S$SR_pool,CRR=S$CRR_pool,common=ix(common),old_only=ix(setdiff(origkeys,common)),alt_only=ix(setdiff(altkeys,common)))
stopifnot(all(lengths(pool)>0),!anyNA(unlist(pool)),length(pool$old_only)==length(pool$alt_only))
prop <- length(common)/40
E <- arm*(C$G%*%(1-arm))+(1-arm)*(C$G%*%arm)
stopifnot(all(E>0))
invE <- 1/E; sat <- 1-exp(-E/C$kappa)
cdf <- lapply(pool,function(j)seq_along(j)/length(j));grid <- c(0,.35)
set.seed(126092);maxb <- 0;maxeta <- 0
for(i in c(S$SR_pool[1:3],S$CRR_pool[1:3],ix(keys))) for(flip in 0:1) {
  a <- if(flip) 1-arm[,i] else arm[,i]
  u <- b+drop(roots[[2]]%*%rnorm(n))
  cross <- C$G*outer(a,a,'!=');el0 <- u+log(.5)*a
  target <- (1-.35*sat[,i])*el0+.35*sat[,i]*drop(cross%*%el0)/rowSums(cross)
  maxeta <- max(maxeta,abs(check_eta(a,C$G,u,invE[,i],sat[,i],log(.5),.35)-target))
  y <- rbinom(n,n_distinct,plogis(target)); el <- log((y+.5)/(n_distinct-y+.5))
  if(i<=ncol(S$A)) z <- coef(lm(el~a+factor(v$strat)+b))['a'] else {
    cl <- new_ids[,i-ncol(S$A)-ncol(C$A_ds)]
    f <- function(t) as.vector(tapply(t,cl,mean))
    dat <- data.frame(e=f(el),a=f(a),s=factor(f(v$strat)),b=f(b)); z <- coef(lm(e~a+s+b,dat))['a']
  }
  maxb <- max(maxb,abs(z-(1-2*flip)*sum(weights[,i]*el)))
}
stopifnot(maxeta<1e-11,maxb<1e-11,sum(n_distinct)==10281L)
cat(sprintf('Candidate overlap by joint signature and partition %d/40; pilot qualification max eta %.3g, max coef %.3g.\n',length(common),maxeta,maxb))

tasks <- expand.grid(field=seq_along(roots),batch=seq_len(J))
t0 <- proc.time()
one <- function(i) {
  fi <- tasks$field[i]; ji <- tasks$batch[i]
  seed <- 2950000L+fi*10000L+ji+if(mode=='pilot') 90000L else 0L;set.seed(seed)
  draws <- run_batch(B,arm,weights,invE,sat,C$G,roots[[fi]],b,n_distinct,n_distinct,pool,cdf,grid)
  make <- function(m) {
    v <- apply(m[,,,1,drop=FALSE],c(2,3),mean)
    rbind(SR=v[1,],CRR=v[2,],deposited=prop*v[3,]+(1-prop)*v[4,],alternative=prop*v[3,]+(1-prop)*v[5,])
  }
  mse <- make(draws); bias <- make(attr(draws,'bias'))
  data.frame(field=fields[fi],batch=ji,seed=seed,c=rep(grid,each=4),design=rep(rownames(mse),2),mse=as.vector(mse),bias=as.vector(bias))
}
out <- parallel::mclapply(seq_len(nrow(tasks)),one,mc.cores=workers,mc.set.seed=FALSE)
stopifnot(all(vapply(out,is.data.frame,TRUE)))
df <- do.call(rbind,out)
write.csv(df,file.path(dest,paste0('outcomes_',mode,'_batches.csv')),row.names=FALSE)
cat(sprintf('%d pairs per stratum/batch; %d batches per field; %d workers; outcome compute elapsed %.3f seconds.\n',B,J,workers,(proc.time()-t0)[3]))
