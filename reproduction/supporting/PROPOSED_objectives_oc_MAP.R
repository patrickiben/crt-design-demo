#!/usr/bin/env Rscript
# ============================================================================
# Public-data edition. OPERATING CHARACTERISTICS OF DESIGN-SELECTION OBJECTIVES, at the unit the
# design-selection engine actually randomizes: WHOLE CLUSTERS. Added 2026-09-06 (external review,
# Priority-2 item 2; supersedes PROPOSED_inference_ablation_MAP.R, whose three objectives are the last
# three rows here, re-run in one stream so every number in the table comes from one run).
#
# Six pools drawn from the SAME 331 structurally deduplicated candidate allocations (cluster-level), deduplicated
# exactly as the design engine does so that FULL is the elite pool of the Results:
#   SR-cluster : uniform over all 331 candidates (no objective)
#   CR-cluster : the 40 best on covariate balance alone (Z of Population Balance)
#   CC-cluster : the 40 best on mobility leakage alone
#   TRIM       : the 40 best on balance + mobility leakage (renormalized ensemble weights)
#   CORE       : the 40 best on the ten-metric composite WITHOUT its three topological terms
#   FULL       : the 40 best on the full ten-metric composite (the featured objective)
# Three estimators (naive ITT; core-zone; spillover-adjusted, DGM-matched) x c in {0, 0.2, 0.35, 0.5},
# each cell with a separate delta=0 null run for Type-I. Design-level diagnostics per pool use the
# operating-characteristics engine's own gravity flux and 2-covariate imbalance, so they are comparable
# with the site-level figures of Tables 1-3. OC machinery ported verbatim from the main engine.
# ============================================================================
set.seed(20260612)
BASE <- Sys.getenv("CCR_OUT", ".")
CACHE <- Sys.getenv("CCR_CACHE", "cache"); dir.create(BASE, showWarnings=FALSE, recursive=TRUE)
gd <- readRDS(file.path(CACHE, "ds_foundation.rds"))$gd
rf_full <- readRDS(file.path(CACHE, "ds_results.rds"))
# 2026-09-06b: deduplicate EXACTLY as the design engine does (keep the highest-composite representative of each
# partition, not the first occurrence), so that the FULL pool below is the elite pool the Results report (37/3/0 at
# K=8/12/16), and take the composite from the deposited column rather than recomputing it.
o_ <- order(-rf_full$composite_score); rf <- rf_full[o_, , drop=FALSE][!duplicated(rf_full$scheme_sig[o_]), , drop=FALSE]
cat(sprintf("candidate frame after engine-faithful dedup: %d partitions\n", nrow(rf)))
n <- nrow(gd)
v <- data.frame(code=gd$village_code, strat=gd$county, lon=gd$village_long, lat=gd$village_lat, dens=gd$hhDensity, p0=gd$mrate_5/100, N=gd$hhDensity)
hav <- function(la1,lo1,la2,lo2){R<-6371;toR<-pi/180;dphi<-(la2-la1)*toR;dl<-(lo2-lo1)*toR;a<-sin(dphi/2)^2+cos(la1*toR)*cos(la2*toR)*sin(dl/2)^2;2*R*asin(pmin(1,sqrt(a)))}
D <- matrix(0,n,n); for(i in 1:n) for(j in 1:n) if(i!=j) D[i,j]<-hav(v$lat[i],v$lon[i],v$lat[j],v$lon[j])
Dfloor <- pmax(D,0.05); diag(Dfloor) <- Inf
G <- outer(v$dens,v$dens)/(Dfloor^2); diag(G)<-0
kappa <- 0.5*rowSums(G); kappa[kappa<=0]<-1
logit<-function(p) log(p/(1-p)); expit<-function(x) 1/(1+exp(-x))
simulate_outcomes <- function(a, delta, cstrength){
  eta0 <- logit(v$p0)+delta*a
  crossG <- G*outer(a,a,function(x,y) as.numeric(x!=y)); E<-rowSums(crossG)
  s <- 1-exp(-E/kappa); etabar_cross <- ifelse(E>0,(crossG%*%eta0)[,1]/E,eta0)
  eta <- (1-cstrength*s)*eta0+(cstrength*s)*etabar_cross; p<-expit(eta)
  lbar <- ifelse(E>0,(crossG%*%logit(v$p0))[,1]/E,logit(v$p0))
  list(y=rbinom(n,v$N,p), B=s, s=s, dspill=s*(lbar-logit(v$p0))) }
estimate <- function(y,a,p0,strat,Nv,core_keep=NULL,expo=NULL){
  df<-data.frame(y=y,N=Nv,arm=a,strat=factor(strat),p0=qlogis(p0)); if(!is.null(expo)){df$s<-expo$s; df$dspill<-expo$dspill}
  if(!is.null(core_keep)) df<-df[core_keep,]; if(length(unique(df$arm))<2) return(rep(NA,4))
  terms<-c("arm", if(length(unique(df$strat))>=2) "strat","p0", if(!is.null(expo)) c("s","arm:s","dspill"))
  fit<-tryCatch(suppressWarnings(glm(reformulate(terms,response="cbind(y, N - y)"),binomial,df)),error=function(e) NULL)
  if(is.null(fit)||!"arm"%in%rownames(summary(fit)$coefficients)) return(rep(NA,4))
  s<-summary(fit)$coefficients; e<-s["arm","Estimate"]; se<-s["arm","Std. Error"]; c(e,e-1.96*se,e+1.96*se,s["arm","Pr(>|z|)"]) }
run_cell <- function(delta_true, cstr, Apool, est, nrep){ M<-matrix(NA,nrep,4)
  for(r in 1:nrep){ a<-Apool[, sample(ncol(Apool),1)]; sim<-simulate_outcomes(a,delta_true,cstr)
    keep<-if(est=="corezone") which(sim$B<=quantile(sim$B,0.70)) else NULL
    expo<-if(est=="adjusted") list(s=sim$s,dspill=sim$dspill) else NULL
    M[r,]<-tryCatch(estimate(sim$y,a,v$p0,v$strat,v$N,keep,expo),error=function(e) rep(NA,4)) }
  M<-M[stats::complete.cases(M),,drop=FALSE]
  c(bias=mean(M[,1])-delta_true, rmse=sqrt(mean((M[,1]-delta_true)^2)), cover=mean(M[,2]<=delta_true & M[,3]>=delta_true), reject=mean(M[,4]<0.05), nrep=nrow(M)) }

# ---- candidate allocations + objective rankings ----
A_ds <- sapply(rf$scheme_sig, function(sig){ tr<-as.integer(strsplit(sig,"_")[[1]]); as.integer(seq_len(n) %in% tr) })
ensemble_weights <- function(Dm){ Dm<-Dm[stats::complete.cases(Dm),,drop=FALSE]; if(nrow(Dm)<3) return(rep(1/ncol(Dm),ncol(Dm)))
  Dn<-apply(Dm,2,function(x){r<-diff(range(x)); if(r==0) rep(0.5,length(x)) else (x-min(x))/r})
  sigma<-apply(Dn,2,sd); R<-suppressWarnings(cor(Dn)); R[is.na(R)]<-0
  critic<-sigma*apply(R,2,function(c) sum(1-c)); critic<-critic/sum(critic)
  p<-sweep(Dn,2,colSums(Dn)+1e-9,"/"); ent<- -apply(p*log(p+1e-12),2,sum)/log(nrow(Dn)); entw<-(1-ent)/sum(1-ent)
  B<-250; rv<-matrix(0,B,ncol(Dm)); for(b in 1:B){idx<-sample(nrow(Dn),replace=TRUE); rv[b,]<-apply(Dn[idx,,drop=FALSE],2,function(x) mean(rank(x)))}
  stab<-1/(apply(rv,2,var)+1e-6); stabw<-stab/sum(stab)
  wf<-exp((log(pmax(critic,1e-6))+log(pmax(entw,1e-6))+log(pmax(stabw,1e-6)))/3); wf/sum(wf) }
d_cols <- paste0("d_",c("balance","wasser","euler","persistence_gap","vfe","density_symmetry","contam_auc","spatial_mixing","frontier_auc_exposure","mobility_auc_leakage"))
wmet <- ensemble_weights(as.matrix(rf_full[,d_cols])); names(wmet)<-d_cols   # weights on results_full, as the engine (line 247)
stopifnot(max(abs(as.numeric(as.matrix(rf_full[,d_cols]) %*% wmet) - rf_full$composite_score)) < 1e-9)  # must reproduce the deposited composite
full_comp <- rf$composite_score                                                # the deposited composite itself
wt <- wmet[c("d_balance","d_mobility_auc_leakage")]; wt <- wt/sum(wt)
trim_comp <- as.numeric(as.matrix(rf[,c("d_balance","d_mobility_auc_leakage")]) %*% wt)
topo <- c("d_euler","d_persistence_gap","d_vfe"); core_cols <- setdiff(d_cols, topo)
wc <- wmet[core_cols]; wc<-wc/sum(wc); core_comp <- as.numeric(as.matrix(rf[,core_cols]) %*% wc)
POOLN <- 40
pools <- list(
  "SR-cluster" = seq_len(nrow(rf)),
  "CR-cluster" = order(-rf$d_balance)[1:POOLN],
  "CC-cluster" = order(-rf$d_mobility_auc_leakage)[1:POOLN],
  "TRIM"       = order(-trim_comp)[1:POOLN],
  "CORE"       = order(-core_comp)[1:POOLN],
  "FULL"       = order(-full_comp)[1:POOLN])
# design-level diagnostics on the OC engine's own scale
zc <- function(x)(x-mean(x))/sd(x); covmat <- cbind(zc(v$p0), zc(log(v$dens)))
bal_vec <- apply(A_ds, 2, function(a) sum(abs(colMeans(covmat[a==1,,drop=FALSE])-colMeans(covmat[a==0,,drop=FALSE]))))
contam_vec <- 2*colSums(A_ds*(G%*%(1-A_ds)))
expo_vec <- apply(A_ds, 2, function(a){cr<-G*outer(a,a,function(x,y) as.numeric(x!=y)); mean(1-exp(-rowSums(cr)/kappa))})
pool_tab <- do.call(rbind, lapply(names(pools), function(pn){ idx <- pools[[pn]]
  data.frame(pool=pn, size=length(idx), mean_cross_arm_leakage=mean(contam_vec[idx]), mean_covariate_imbalance=round(mean(bal_vec[idx]),3),
    mean_realized_exposure=round(mean(expo_vec[idx]),3),
    n_K8=sum(rf$k_value[idx]==8), n_K12=sum(rf$k_value[idx]==12), n_K16=sum(rf$k_value[idx]==16),
    overlap_with_FULL=length(intersect(idx, pools[["FULL"]])), row.names=NULL) }))
cat("\n-- pools --\n"); print(pool_tab, row.names=FALSE)
write.csv(pool_tab, file.path(BASE, "PROPOSED_objectives_pools_MAP.csv"), row.names=FALSE)

NREP <- as.integer(Sys.getenv("NREP","1500")); DELTA <- log(0.5)
cat(sprintf("\n=== OPERATING CHARACTERISTICS OF DESIGN-SELECTION OBJECTIVES (cluster-level) | n=%d, delta=%.3f, nrep=%d ===\n", n, DELTA, NREP))
rows <- list()
for(cc in c(0,0.2,0.35,0.5)) for(pn in names(pools)) { Ap <- A_ds[, pools[[pn]], drop=FALSE]
  for(est in c("naive","corezone","adjusted")){
    alt <- run_cell(DELTA, cc, Ap, est, NREP); nul <- run_cell(0, cc, Ap, est, NREP)
    rows[[length(rows)+1]] <- data.frame(c=cc, pool=pn, estimator=est, bias=round(alt["bias"],3), rmse=round(alt["rmse"],3), cover=round(alt["cover"],3), typeI=round(nul["reject"],3), power=round(alt["reject"],3), nrep=alt["nrep"], row.names=NULL)
    cat(sprintf("  c=%.2f %-10s %-9s bias %+.3f rmse %.3f cover %.3f typeI %.3f power %.3f\n", cc, pn, est, alt["bias"], alt["rmse"], alt["cover"], nul["reject"], alt["reject"])) } }
R <- do.call(rbind, rows)
write.csv(R, file.path(BASE, "PROPOSED_objectives_oc_MAP.csv"), row.names=FALSE)
cat("\nwrote PROPOSED_objectives_oc_MAP.csv and PROPOSED_objectives_pools_MAP.csv\n")
