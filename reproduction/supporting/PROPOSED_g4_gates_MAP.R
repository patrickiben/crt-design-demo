#!/usr/bin/env Rscript
# ============================================================================
# G4 statistical-robustness gates for the public MAP operating-characteristics engine:
#   (1) NULL CALIBRATION  -- under the true null (delta=0, c=0) the naive test must not
#       manufacture significance: measured false-positive rate at alpha=0.05 + KS uniformity
#       of the p-values.
#   (2) METHOD INVARIANCE / WEAK-BASELINE CHECK -- does the CRR-beats-SR advantage survive a
#       STRONGER estimator (an overdispersion-robust quasi-binomial GLM), or is it an artifact
#       of the plain binomial GLM?
# Setup (data, geometry, kernel, pool, designs) is VERBATIM from PROPOSED_estimand_and_calibration_MAP.R.
# Portable: CCR_CACHE (public MAP cache), CCR_OUT (outputs). Pure base R + malariaAtlas.
# ============================================================================
suppressWarnings(suppressMessages({ library(stats) }))
set.seed(20260610)
BASE <- Sys.getenv("CCR_OUT", ".")
CACHE <- Sys.getenv("CCR_CACHE", "cache"); dir.create(CACHE, showWarnings=FALSE, recursive=TRUE); dir.create(BASE, showWarnings=FALSE, recursive=TRUE)
suppressMessages(suppressWarnings(library(malariaAtlas)))
rds <- file.path(CACHE, "map_pr_uganda.rds")
if (file.exists(rds)) pr <- readRDS(rds) else { pr <- suppressMessages(getPR(country="Uganda", species="Pf")); saveRDS(pr, rds) }
if (is.null(pr$prev)) pr$prev <- pr$positive/pr$examined
w <- pr[is.finite(pr$year_start)&pr$year_start>=2009&is.finite(pr$latitude)&is.finite(pr$longitude)&is.finite(pr$examined)&pr$examined>0&is.finite(pr$prev), c("latitude","longitude","examined","prev","year_start")]
names(w) <- c("lat","lon","mass","prev","year"); w$key <- paste(round(w$lat,3), round(w$lon,3))
w <- do.call(rbind, lapply(split(w,w$key), function(g) data.frame(lat=g$lat[1], lon=g$lon[1], mass=sum(g$mass), prev=sum(g$prev*g$mass)/sum(g$mass), year=max(g$year))))
v <- data.frame(code=seq_len(nrow(w)), lon=w$lon, lat=w$lat, dens=w$mass, p0=w$prev, N=w$mass)
v <- v[stats::complete.cases(v[,c("lon","lat","dens","p0","N")]) & v$N>=30 & v$p0>0 & v$p0<1, ]
v$strat <- as.integer(v$lat>=median(v$lat))+1L   # 2026-09-05: filter first, then split (28/29), matching the engine and the text
n <- nrow(v); cat(sprintf("PUBLIC MAP geography: %d sites\n", n))
hav <- function(la1,lo1,la2,lo2){R<-6371;toR<-pi/180;dphi<-(la2-la1)*toR;dl<-(lo2-lo1)*toR;a<-sin(dphi/2)^2+cos(la1*toR)*cos(la2*toR)*sin(dl/2)^2;2*R*asin(pmin(1,sqrt(a)))}
D<-matrix(0,n,n); for(i in 1:n) for(j in 1:n) if(i!=j) D[i,j]<-hav(v$lat[i],v$lon[i],v$lat[j],v$lon[j])
Dfloor<-pmax(D,0.05); diag(Dfloor)<-Inf; G<-outer(v$dens,v$dens)/(Dfloor^2); diag(G)<-0
kappa<-0.5*rowSums(G); kappa[kappa<=0]<-1
strata<-split(seq_len(n),v$strat); rand_alloc<-function(){a<-integer(n);for(idx in strata)a[idx]<-sample(rep(c(1L,0L),length.out=length(idx)));a}
POOL<-6000; A<-vapply(seq_len(POOL),function(.) rand_alloc(),integer(n))
zc<-function(x)(x-mean(x))/sd(x); covmat<-cbind(zc(v$p0),zc(log(v$dens)))
bal_vec<-apply(A,2,function(a) sum(abs(colMeans(covmat[a==1,,drop=FALSE])-colMeans(covmat[a==0,,drop=FALSE]))))
contam_vec<-2*colSums(A*(G%*%(1-A)))
SR_pool<-seq_len(POOL); CR_pool<-which(bal_vec<=quantile(bal_vec,0.25)); CRR_pool<-order(rank(bal_vec)+rank(contam_vec))[1:40]

logit<-function(p) log(p/(1-p)); expit<-function(x) 1/(1+exp(-x))
simulate<-function(a,delta,cstr){eta0<-logit(v$p0)+delta*a
  crossG<-G*outer(a,a,function(x,y) as.numeric(x!=y)); E<-rowSums(crossG); s<-1-exp(-E/kappa)
  etabar<-ifelse(E>0,(crossG%*%eta0)[,1]/E,eta0); eta<-(1-cstr*s)*eta0+(cstr*s)*etabar
  list(y=rbinom(n,round(v$N),expit(eta)), B=s)}
# estimator: family = binomial (plain) or quasibinomial (overdispersion-robust, the "stronger" method)
estimate<-function(y,a,fam,logitcov=FALSE){df<-data.frame(y=y,N=round(v$N),arm=a,strat=factor(v$strat),p0=if(logitcov) qlogis(v$p0) else v$p0)
  terms<-c("arm",if(length(unique(df$strat))>=2)"strat","p0")
  fit<-tryCatch(suppressWarnings(glm(reformulate(terms,response="cbind(y, N - y)"),fam,df)),error=function(e) NULL)
  if(is.null(fit)||!"arm"%in%rownames(summary(fit)$coefficients)) return(rep(NA,4))
  s<-summary(fit)$coefficients; e<-s["arm","Estimate"]; se<-s["arm","Std. Error"]; c(e,e-1.96*se,e+1.96*se,s["arm", 4L])}

## ---- GATE 1: NULL CALIBRATION (delta=0, c=0) ----
## Reported for BOTH covariate scales: raw p0 (the original misspecification) vs qlogis(p0) (the shipped fix).
## Raw p0 manufactures significance on this large-denominator survey geography (FPR ~0.33, KS~0); entering the
## baseline covariate on the log-odds scale restores calibration (FPR ~0.05-0.06, uniform p-values). The engine
## PROPOSED_estimand_and_calibration_MAP.R uses the logit scale.
K<-as.integer(Sys.getenv("KNULL","400"))
for(scale in c(FALSE,TRUE)){ pv<-numeric(0)
  for(r in 1:K){a<-A[,SR_pool[sample(length(SR_pool),1)]]; sim<-simulate(a,0,0)
    est<-estimate(sim$y,a,binomial,logitcov=scale); if(!is.na(est[4])) pv<-c(pv,est[4])}
  fpr<-mean(pv<0.05); ks<-suppressWarnings(ks.test(pv,"punif")$p.value)
  cat(sprintf("\n=== GATE 1 NULL CALIBRATION (delta=0, c=0, K=%d, covariate scale = %s) ===\n", length(pv), if(scale) "qlogis(p0) [SHIPPED]" else "raw p0 [misspecified]"))
  cat(sprintf("  false-positive rate @0.05 = %.3f  (target <= 0.05; MCSE ~ %.3f)\n", fpr, sqrt(0.05*0.95/length(pv))))
  cat(sprintf("  KS p-value vs Uniform(0,1) = %.3f  (>0.05 = p-values look uniform)\n", ks))
  cat(sprintf("  VERDICT: %s\n", if(fpr<=0.08 && ks>0.05) "PASS (test does not manufacture significance)" else "REVIEW (size or uniformity off; use permutation inference)")) }

## ---- GATE 2: METHOD INVARIANCE / WEAK-BASELINE (c=0.35, does CRR>SR survive a stronger estimator?) ----
NREP<-as.integer(Sys.getenv("NREP","800")); DELTA<-log(0.5); CSTR<-0.35
oc<-function(pool,fam){M<-matrix(NA_real_,NREP,4)
  for(r in 1:NREP){a<-A[,pool[sample(length(pool),1)]]; sim<-simulate(a,DELTA,CSTR); M[r,]<-estimate(sim$y,a,fam)}
  M<-M[complete.cases(M),,drop=FALSE]; c(bias=mean(M[,1])-DELTA, cover=mean(M[,2]<=DELTA & M[,3]>=DELTA))}
cat(sprintf("\n=== GATE 2 METHOD INVARIANCE (c=0.35, nrep=%d): does CRR beat SR under a STRONGER estimator? ===\n",NREP))
cat(sprintf("%-14s %10s %10s | %10s %10s\n","estimator","SR bias","CRR bias","SR cover","CRR cover"))
for(fam in list(binomial=binomial(), quasibinomial=quasibinomial())){
  nm<-fam$family; rs<-oc(SR_pool,fam); rc<-oc(CRR_pool,fam)
  cat(sprintf("%-14s %10.3f %10.3f | %10.3f %10.3f  %s\n", nm, rs["bias"],rc["bias"],rs["cover"],rc["cover"],
      if(rc["bias"]<rs["bias"] && rc["cover"]>=rs["cover"]-0.01) "<- CRR advantage holds" else "<- CHECK"))}
cat("\nInterpretation: if the CRR<SR bias gap and CRR>=SR coverage hold under BOTH the plain binomial and the\n")
cat("overdispersion-robust quasi-binomial GLM, the advantage is not an artifact of a weak (plain-GLM) baseline.\n")
