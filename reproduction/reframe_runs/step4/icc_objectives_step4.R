#!/usr/bin/env Rscript
# Public-data edition. Cluster-level extension of PROPOSED_objectives_oc_MAP.R, added 2026-10-18 (deposit v1.2).
# Two referee findings: (G5-domain-01) the "SR-cluster" comparator draws over eight partitions at K = 8/12/16
# (132/99/100), while the FULL pool is 37/3/0, so it confounds the composite with resolution; and (G5-stats-01,
# G5-causal-05) the DGM has no between-site or between-cluster variance, so the whole-cluster coverage, size and
# power describe ICC = 0 and site-level binomial GLMs that ignore the cluster.
# Pools: the six deposited pools, unchanged, plus three resolution-matched no-objective comparators:
#   SR-K8       uniform over all K = 8 candidate allocations
#   SR-FULLmix  partition drawn with FULL's own partition mix, then uniform over that partition's allocations
#   SR-Spec8    uniform over the featured Spectral K = 8 partition's allocations
# DGM: the deposited blend, plus a cluster intercept v_k and a site intercept u_i on the latent log-odds BEFORE the
# blend, each with variance tau^2/2, where tau^2 gives the site-level latent ICC tau^2/(tau^2 + pi^2/3) of the grid.
# Cluster labels are recovered from the candidate frame: two sites share a cluster iff they take the same arm in
# every allocation of their partition (checked: exactly K clusters in each of the eight partitions).
# Analyses per replicate: (1) the deposited site-level binomial GLM; (2) GLMM with cluster and site random
# intercepts, Wald interval; (3) for naive and core-zone, the two-stage cluster-level analysis of Hayes and
# Moulton: site empirical logits regressed on stratum and baseline without arm, residuals averaged by cluster,
# two-sample t on the cluster means (df = clusters - 2).
# STEP 4 (2026-12-02): adds (4) cluster ANCOVA beside (3), with nothing else changed: the site empirical logits and the
# logit baseline risk are averaged by cluster, and the cluster means are regressed on arm, stratum and baseline risk,
# t interval on the residual df (clusters - 4). It uses no random numbers, so every earlier column must reproduce exactly.
suppressWarnings(suppressMessages({ library(stats); library(parallel); library(lme4) }))
set.seed(20260612)
CACHE <- Sys.getenv("CCR_CACHE", "cache"); OUT <- Sys.getenv("CCR_OUT", "."); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
VS <- Sys.getenv("CCR_VARSTRUCT", "split"); CELLS <- Sys.getenv("CCR_CELLS", "all")   # STEP 1 (2026-12-02): variance structure and cell subset
gd <- readRDS(file.path(CACHE, "ds_foundation.rds"))$gd
rf_full <- readRDS(file.path(CACHE, "ds_results.rds"))
o_ <- order(-rf_full$composite_score); rf <- rf_full[o_, , drop=FALSE][!duplicated(rf_full$scheme_sig[o_]), , drop=FALSE]
n <- nrow(gd)
v <- data.frame(code=gd$village_code, strat=gd$county, lon=gd$village_long, lat=gd$village_lat, dens=gd$hhDensity, p0=gd$mrate_5/100, N=gd$hhDensity)
hav <- function(la1,lo1,la2,lo2){R<-6371;toR<-pi/180;dphi<-(la2-la1)*toR;dl<-(lo2-lo1)*toR;a<-sin(dphi/2)^2+cos(la1*toR)*cos(la2*toR)*sin(dl/2)^2;2*R*asin(pmin(1,sqrt(a)))}
D <- matrix(0,n,n); for(i in 1:n) for(j in 1:n) if(i!=j) D[i,j]<-hav(v$lat[i],v$lon[i],v$lat[j],v$lon[j])
Dfloor <- pmax(D,0.05); diag(Dfloor) <- Inf
G <- outer(v$dens,v$dens)/(Dfloor^2); diag(G)<-0
kappa <- 0.5*rowSums(G); kappa[kappa<=0]<-1
# STEP 2 (2026-12-02): half the latent variance as a smooth spatial effect, exponential correlation exp(-d / RANGE_KM),
# built from great-circle distances, the same for every design; the other half independent at the site.
RANGE_KM <- as.numeric(Sys.getenv("CCR_RANGE_KM", "NA"))
if (VS == "spatial") { stopifnot(is.finite(RANGE_KM), RANGE_KM > 0); CHOL <- t(chol(exp(-D / RANGE_KM) + diag(1e-10, n))) }
spatial_u <- function(sd_total) sqrt(sd_total^2/2) * as.numeric(CHOL %*% rnorm(n)) + rnorm(n, 0, sqrt(sd_total^2/2))
logit<-function(p) log(p/(1-p)); expit<-function(x) 1/(1+exp(-x))
A_ds <- sapply(rf$scheme_sig, function(sig){ tr<-as.integer(strsplit(sig,"_")[[1]]); as.integer(seq_len(n) %in% tr) })
# ---- deposited objective rankings, verbatim ----
ensemble_weights <- function(Dm){ Dm<-Dm[stats::complete.cases(Dm),,drop=FALSE]; if(nrow(Dm)<3) return(rep(1/ncol(Dm),ncol(Dm)))
  Dn<-apply(Dm,2,function(x){r<-diff(range(x)); if(r==0) rep(0.5,length(x)) else (x-min(x))/r})
  sigma<-apply(Dn,2,sd); R<-suppressWarnings(cor(Dn)); R[is.na(R)]<-0
  critic<-sigma*apply(R,2,function(c) sum(1-c)); critic<-critic/sum(critic)
  p<-sweep(Dn,2,colSums(Dn)+1e-9,"/"); ent<- -apply(p*log(p+1e-12),2,sum)/log(nrow(Dn)); entw<-(1-ent)/sum(1-ent)
  B<-250; rv<-matrix(0,B,ncol(Dm)); for(b in 1:B){idx<-sample(nrow(Dn),replace=TRUE); rv[b,]<-apply(Dn[idx,,drop=FALSE],2,function(x) mean(rank(x)))}
  stab<-1/(apply(rv,2,var)+1e-6); stabw<-stab/sum(stab)
  wf<-exp((log(pmax(critic,1e-6))+log(pmax(entw,1e-6))+log(pmax(stabw,1e-6)))/3); wf/sum(wf) }
d_cols <- paste0("d_",c("balance","wasser","euler","persistence_gap","vfe","density_symmetry","contam_auc","spatial_mixing","frontier_auc_exposure","mobility_auc_leakage"))
wmet <- ensemble_weights(as.matrix(rf_full[,d_cols])); names(wmet)<-d_cols
stopifnot(max(abs(as.numeric(as.matrix(rf_full[,d_cols]) %*% wmet) - rf_full$composite_score)) < 1e-9)
full_comp <- rf$composite_score
wt <- wmet[c("d_balance","d_mobility_auc_leakage")]; wt <- wt/sum(wt)
trim_comp <- as.numeric(as.matrix(rf[,c("d_balance","d_mobility_auc_leakage")]) %*% wt)
topo <- c("d_euler","d_persistence_gap","d_vfe"); core_cols <- setdiff(d_cols, topo)
wc <- wmet[core_cols]; wc<-wc/sum(wc); core_comp <- as.numeric(as.matrix(rf[,core_cols]) %*% wc)
POOLN <- 40
part <- paste(rf$method, rf$k_value)
FULL <- order(-full_comp)[1:POOLN]
mix <- table(part[FULL])
pools <- list(
  "SR-cluster" = seq_len(nrow(rf)),
  "CR-cluster" = order(-rf$d_balance)[1:POOLN],
  "CC-cluster" = order(-rf$d_mobility_auc_leakage)[1:POOLN],
  "TRIM"       = order(-trim_comp)[1:POOLN],
  "CORE"       = order(-core_comp)[1:POOLN],
  "FULL"       = FULL,
  "SR-K8"      = which(rf$k_value == 8),
  "SR-FULLmix" = which(part %in% names(mix)),
  "SR-Spec8"   = which(part == "Spectral 8"))
# sampler: uniform over the pool, except SR-FULLmix, which first draws a partition with FULL's mix
draw <- function(pn) { idx <- pools[[pn]]
  if (pn == "SR-FULLmix") { p <- sample(names(mix), 1, prob = as.numeric(mix)); idx <- which(part == p) }
  idx[sample.int(length(idx), 1)] }
# ---- cluster labels recovered from the allocations of each partition ----
CL <- matrix(NA_integer_, n, ncol(A_ds))
for (p in unique(part)) { idx <- which(part == p)
  key <- apply(A_ds[, idx, drop = FALSE], 1, paste, collapse = "")
  lab <- as.integer(factor(key)); k <- rf$k_value[idx[1]]
  if (length(unique(lab)) != k) stop("cluster recovery failed for ", p)
  for (j in idx) { stopifnot(all(tapply(A_ds[, j], lab, function(x) length(unique(x))) == 1)); CL[, j] <- lab } }
# STEP 4: every cluster lies inside one stratum in every allocation, so a cluster has one stratum label
stopifnot(all(vapply(seq_len(ncol(CL)), function(j) all(tapply(v$strat, CL[, j], function(x) length(unique(x))) == 1), logical(1))))
cat("pools:", paste(sprintf("%s=%d", names(pools), lengths(pools)), collapse = " "), "\n")
cat("FULL partition mix:", paste(sprintf("%s:%d", names(mix), as.integer(mix)), collapse = " "), "\n")

simulate_outcomes <- function(a, cl, delta, cstrength, tau) {
  sc <- tau / sqrt(2)
  eta0 <- logit(v$p0) + (if (VS == "spatial") spatial_u(tau) else if (VS == "site") rnorm(n, 0, tau) else rnorm(max(cl), 0, sc)[cl] + rnorm(n, 0, sc)) + delta*a   # STEP 1: "site" puts all between-site variance at the site
  crossG <- G*outer(a,a,function(x,y) as.numeric(x!=y)); E<-rowSums(crossG)
  s <- 1-exp(-E/kappa); etabar_cross <- ifelse(E>0,(crossG%*%eta0)[,1]/E,eta0)
  eta <- (1-cstrength*s)*eta0+(cstrength*s)*etabar_cross; p<-expit(eta)
  lbar <- ifelse(E>0,(crossG%*%logit(v$p0))[,1]/E,logit(v$p0))
  list(y=rbinom(n,v$N,p), B=s, s=s, dspill=s*(lbar-logit(v$p0))) }
estimate3 <- function(y, a, cl, core_keep = NULL, expo = NULL) {
  df <- data.frame(y=y, N=v$N, arm=a, strat=factor(v$strat), p0=qlogis(v$p0), cl=factor(cl), site=factor(seq_len(n)))
  if (!is.null(expo)) { df$s <- expo$s; df$dspill <- expo$dspill }
  if (!is.null(core_keep)) df <- df[core_keep, ]
  res <- rep(NA_real_, 16)   # STEP 4: 13 to 16 hold cluster ANCOVA
  if (length(unique(df$arm)) < 2) return(res)
  terms <- c("arm", if (length(unique(df$strat)) >= 2) "strat", "p0", if (!is.null(expo)) c("s","arm:s","dspill"))
  fit <- tryCatch(suppressWarnings(glm(reformulate(terms, response="cbind(y, N - y)"), binomial, df)), error=function(e) NULL)
  if (!is.null(fit)) { cf <- summary(fit)$coefficients
    if ("arm" %in% rownames(cf)) { e <- cf["arm",1]; se <- cf["arm",2]; res[1:4] <- c(e, e-1.96*se, e+1.96*se, cf["arm",4]) } }
  # stratum adjustment only where both arms remain in every stratum after censoring; otherwise the stratum term is
  # collinear with arm, lme4 drops arm, and a first-stage stratum residualization would absorb the treatment effect
  both <- all(tapply(df$arm, df$strat, function(x) length(unique(x))) == 2)
  terms_m <- if (both) terms else setdiff(terms, "strat")
  gm <- tryCatch(suppressWarnings(suppressMessages(glmer(reformulate(c(terms_m, "(1|cl)", "(1|site)"), response="cbind(y, N - y)"),
          family=binomial, data=df, nAGQ=1, control=glmerControl(calc.derivs=FALSE)))), error=function(e) NULL)
  if (!is.null(gm)) { cg <- summary(gm)$coefficients
    if ("arm" %in% rownames(cg)) { e <- cg["arm",1]; se <- cg["arm",2]; res[5:8] <- c(e, e-1.96*se, e+1.96*se, 2*pnorm(-abs(e/se))) } }
  if (is.null(expo)) {   # two-stage cluster-level analysis
    df$el <- log((df$y + 0.5) / (df$N - df$y + 0.5))
    st <- tryCatch(lm(reformulate(setdiff(terms_m, "arm"), response="el"), data=df), error=function(e) NULL)
    if (!is.null(st)) { r <- tapply(residuals(st), df$cl, mean); ar <- tapply(df$arm, df$cl, function(x) x[1])
      r <- r[!is.na(r)]; ar <- ar[names(r)]
      if (sum(ar == 1) >= 2 && sum(ar == 0) >= 2) { tt <- t.test(r[ar == 1], r[ar == 0], var.equal = TRUE)
        e <- unname(diff(rev(tt$estimate))); res[9:12] <- c(e, tt$conf.int[1], tt$conf.int[2], tt$p.value) } }
    # STEP 4: cluster ANCOVA on the same sites (after censoring for core-zone); stratum only under the same rule as above
    elc <- tapply(df$el, df$cl, mean); p0c <- tapply(df$p0, df$cl, mean); arc <- tapply(df$arm, df$cl, function(x) x[1])
    stc <- tapply(as.integer(df$strat), df$cl, function(x) x[1]); ok <- !is.na(elc)
    cd <- data.frame(el = elc[ok], arm = arc[ok], p0 = p0c[ok], strat = factor(stc[ok]))
    if (sum(cd$arm == 1) >= 2 && sum(cd$arm == 0) >= 2) {
      fa <- tryCatch(lm(reformulate(c("arm", if (both && nlevels(cd$strat) >= 2) "strat", "p0"), response = "el"), data = cd), error = function(e) NULL)
      if (!is.null(fa) && df.residual(fa) >= 1 && !is.na(coef(fa)["arm"])) { ca <- summary(fa)$coefficients; ci <- confint(fa, "arm")
        res[13:16] <- c(ca["arm", 1], ci[1], ci[2], ca["arm", 4]) } } }
  res }
cell <- function(pn, est, delta, cc, tau, nrep, seed) {
  set.seed(seed); M <- matrix(NA_real_, nrep, 16)   # STEP 4
  for (r in 1:nrep) { j <- draw(pn); a <- A_ds[, j]; cl <- CL[, j]
    sim <- simulate_outcomes(a, cl, delta, cc, tau)
    keep <- if (est == "corezone") which(sim$B <= quantile(sim$B, 0.70)) else NULL
    expo <- if (est == "adjusted") list(s=sim$s, dspill=sim$dspill) else NULL
    M[r, ] <- tryCatch(estimate3(sim$y, a, cl, keep, expo), error=function(e) rep(NA_real_, 16)) }   # STEP 4
  sm <- function(cols) { ok <- stats::complete.cases(M[, cols]); X <- M[ok, cols, drop=FALSE]
    if (!nrow(X)) return(c(NA, NA, NA, NA, 0))
    c(mean(X[,1]) - delta, sqrt(mean((X[,1]-delta)^2)), mean(X[,2] <= delta & X[,3] >= delta), mean(X[,4] < 0.05), nrow(X)) }
  b <- sm(1:4); g <- sm(5:8); l <- sm(9:12); an <- sm(13:16)   # STEP 4
  data.frame(pool=pn, estimator=est, delta=delta, c=cc, tau=round(tau,4), icc=round(tau^2/(tau^2+pi^2/3),3),
    bias=b[1], rmse=b[2], cover_binom=b[3], reject_binom=b[4], n_binom=b[5],
    bias_glmm=g[1], rmse_glmm=g[2], cover_glmm=g[3], reject_glmm=g[4], n_glmm=g[5],
    bias_cl=l[1], rmse_cl=l[2], cover_cl=l[3], reject_cl=l[4], n_cl=l[5],
    bias_anc=an[1], rmse_anc=an[2], cover_anc=an[3], reject_anc=an[4], n_anc=an[5]) }   # STEP 4
NREP <- as.integer(Sys.getenv("NREP", "1500")); CORES <- as.integer(Sys.getenv("CCR_CORES", "8"))
ICC <- c(0, 0.02, 0.05); TAU <- sqrt(ICC*(pi^2/3)/(1-ICC))
grid <- expand.grid(pool=names(pools), est=c("naive","corezone","adjusted"), delta=c(0, log(0.5)), c=c(0, 0.35, 0.5), tau=TAU, stringsAsFactors=FALSE)
grid$seed <- 880000 + seq_len(nrow(grid))
# STEP 1: seeds are assigned on the full deposited grid above, then cells are subset, so each cell keeps its deposited seed
if (CELLS == "ladder") grid <- grid[grid$est %in% c("naive","corezone") & grid$c > 0 & abs(grid$tau - TAU[3]) < 1e-12, ]
if (CELLS == "repro")  grid <- grid[grid$pool %in% c("SR-cluster","SR-K8","FULL","CC-cluster") & grid$est %in% c("naive","corezone") & abs(grid$delta - log(0.5)) < 1e-12 & abs(grid$c - 0.35) < 1e-12 & abs(grid$tau - TAU[3]) < 1e-12, ]
if (CELLS == "spatial") grid <- grid[grid$est %in% c("naive","corezone") & grid$c < 0.4 & abs(grid$tau - TAU[3]) < 1e-12, ]   # STEP 2
if (CELLS == "c0") grid <- grid[grid$est %in% c("naive","corezone") & grid$c == 0 & abs(grid$tau - TAU[3]) < 1e-12, ]   # STEP 3 (2026-12-02): run A, no contamination
# STEP 3, run B (2026-12-02): the panel. Each admissible partition becomes its own pool, uniform over its allocations. The pools are
# added only here, after the deposited grid has taken its seeds, so no deposited cell changes; the panel cells get new seeds.
if (CELLS == "panel") { for (p in sort(unique(part))) pools[[paste0("P-", gsub(" ", "-", p))]] <- which(part == p)
  grid <- expand.grid(pool=paste0("P-", gsub(" ", "-", sort(unique(part)))), est=c("naive","corezone"), delta=c(0, log(0.5)), c=c(0, 0.35), tau=TAU[3], stringsAsFactors=FALSE)
  grid$seed <- 990000 + seq_len(nrow(grid))
  stopifnot(identical(pools[["P-Spectral-8"]], pools[["SR-Spec8"]])) }
T0 <- Sys.time()
cat(sprintf("%d cells x %d replicates on %d cores\n", nrow(grid), NREP, CORES))
res <- mclapply(seq_len(nrow(grid)), function(k) { r <- with(grid[k, ], cell(pool, est, delta, c, tau, NREP, seed))   # STEP 1: progress line per cell
  cat(sprintf("cell %d of %d done (%s %s delta=%.3f c=%.2f) at %.0f s\n", k, nrow(grid), grid$pool[k], grid$est[k], grid$delta[k], grid$c[k], as.numeric(difftime(Sys.time(), T0, units="secs")))); r }, mc.cores=CORES, mc.preschedule=FALSE)
bad <- vapply(res, function(x) !is.data.frame(x), logical(1)); if (any(bad)) { print(res[bad][1]); stop("cells failed: ", sum(bad)) }
out <- do.call(rbind, res)
num <- vapply(out, is.numeric, logical(1)); out[num] <- lapply(out[num], function(x) round(x, 4))
write.csv(cbind(out, seed=grid$seed, varstruct=VS, range_km=RANGE_KM, nrep=NREP), file.path(OUT, sprintf("step4_cluster_%s_%s_range%s_nrep%d.csv", VS, CELLS, if (VS == "spatial") RANGE_KM else "none", NREP)), row.names=FALSE)   # STEP 1: own file name
pool_k <- do.call(rbind, lapply(names(pools), function(pn) data.frame(pool=pn, size=length(pools[[pn]]),
  n_K8=sum(rf$k_value[pools[[pn]]]==8), n_K12=sum(rf$k_value[pools[[pn]]]==12), n_K16=sum(rf$k_value[pools[[pn]]]==16))))
write.csv(pool_k, file.path(OUT, sprintf("step4_pools_%s.csv", CELLS)), row.names=FALSE)   # STEP 1: own file name
print(pool_k, row.names=FALSE)
cat(sprintf("wrote step4_cluster_%s_%s_range%s_nrep%d.csv after %.0f s\n", VS, CELLS, if (VS == "spatial") RANGE_KM else "none", NREP, as.numeric(difftime(Sys.time(), T0, units="secs"))))
