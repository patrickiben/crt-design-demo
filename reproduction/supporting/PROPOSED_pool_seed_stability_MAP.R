#!/usr/bin/env Rscript
# ============================================================================
# Public-data edition. SEED STABILITY OF THE CANDIDATE POOL. Added 2026-09-06 after the sensitivity
# engine, run under a different seed, reproduced the SR and CR rows of Table 1 within Monte-Carlo error
# but returned a visibly different CRR row (core-zone coverage 0.33 against 0.48). The reported
# operating characteristics average over the 40 allocations of ONE elite pool, drawn from ONE realization
# of the 6,000-candidate space; this script re-draws that space under independent seeds and reports the
# between-pool spread of every Table 1 cell for SR and CRR, at c = 0.35. Setup verbatim from the main engine.
# ============================================================================
suppressWarnings(suppressMessages({ library(stats) }))
BASE <- Sys.getenv("CCR_OUT", "."); CACHE <- Sys.getenv("CCR_CACHE", "cache"); dir.create(BASE, showWarnings=FALSE, recursive=TRUE)
suppressMessages(suppressWarnings(library(malariaAtlas)))
rds <- file.path(CACHE, "map_pr_uganda.rds"); pr <- readRDS(rds)
if (is.null(pr$prev)) pr$prev <- pr$positive/pr$examined
w <- pr[is.finite(pr$year_start)&pr$year_start>=2009&is.finite(pr$latitude)&is.finite(pr$longitude)&is.finite(pr$examined)&pr$examined>0&is.finite(pr$prev), c("latitude","longitude","examined","prev","year_start")]
names(w) <- c("lat","lon","mass","prev","year"); w$key <- paste(round(w$lat,3), round(w$lon,3))
w <- do.call(rbind, lapply(split(w,w$key), function(g) data.frame(lat=g$lat[1], lon=g$lon[1], mass=sum(g$mass), prev=sum(g$prev*g$mass)/sum(g$mass), year=max(g$year))))
v <- data.frame(code=seq_len(nrow(w)), lon=w$lon, lat=w$lat, dens=w$mass, p0=w$prev, N=w$mass)
v <- v[stats::complete.cases(v[,c("lon","lat","dens","p0","N")]) & v$N>=30 & v$p0>0 & v$p0<1, ]
v$strat <- as.integer(v$lat>=median(v$lat))+1L; n <- nrow(v)
hav <- function(la1,lo1,la2,lo2){R<-6371;toR<-pi/180;dphi<-(la2-la1)*toR;dl<-(lo2-lo1)*toR;a<-sin(dphi/2)^2+cos(la1*toR)*cos(la2*toR)*sin(dl/2)^2;2*R*asin(pmin(1,sqrt(a)))}
D<-matrix(0,n,n); for(i in 1:n) for(j in 1:n) if(i!=j) D[i,j]<-hav(v$lat[i],v$lon[i],v$lat[j],v$lon[j])
Dfloor<-pmax(D,0.05); diag(Dfloor)<-Inf; G<-outer(v$dens,v$dens)/(Dfloor^2); diag(G)<-0
kappa<-0.5*rowSums(G); kappa[kappa<=0]<-1
strata<-split(seq_len(n),v$strat); rand_alloc<-function(){a<-integer(n);for(idx in strata)a[idx]<-sample(rep(c(1L,0L),length.out=length(idx)));a}
zc<-function(x)(x-mean(x))/sd(x); covmat<-cbind(zc(v$p0),zc(log(v$dens)))
logit<-function(p) log(p/(1-p)); expit<-function(x) 1/(1+exp(-x))
simulate<-function(a,delta,cstr){eta0<-logit(v$p0)+delta*a; cross<-outer(a,a,function(x,y) as.numeric(x!=y)); cG<-G*cross; E<-rowSums(cG); s<-1-exp(-E/kappa)
  etabar<-ifelse(E>0,(cG%*%eta0)[,1]/E,eta0); eta<-(1-cstr*s)*eta0+(cstr*s)*etabar; lbar<-ifelse(E>0,(cG%*%logit(v$p0))[,1]/E,logit(v$p0))
  list(y=rbinom(n,v$N,expit(eta)), s=s, dspill=s*(lbar-logit(v$p0)))}
estimate<-function(y,a,keep=NULL,expo=NULL){df<-data.frame(y=y,N=v$N,arm=a,strat=factor(v$strat),p0=qlogis(v$p0)); if(!is.null(expo)){df$s<-expo$s;df$dspill<-expo$dspill}
  if(!is.null(keep)) df<-df[keep,]; if(length(unique(df$arm))<2) return(rep(NA,4))
  terms<-c("arm",if(length(unique(df$strat))>=2)"strat","p0",if(!is.null(expo))c("s","arm:s","dspill"))
  fit<-tryCatch(suppressWarnings(glm(reformulate(terms,response="cbind(y, N - y)"),binomial,df)),error=function(e) NULL)
  if(is.null(fit)||!"arm"%in%rownames(summary(fit)$coefficients)) return(rep(NA,4))
  s<-summary(fit)$coefficients; e<-s["arm","Estimate"]; se<-s["arm","Std. Error"]; c(e,e-1.96*se,e+1.96*se,s["arm",4L])}
cell<-function(A,pool,est,delta,cstr,nrep){M<-matrix(NA_real_,nrep,4)
  for(r in 1:nrep){a<-A[,pool[sample(length(pool),1)]]; sim<-simulate(a,delta,cstr)
    keep<-if(est=="corezone") which(sim$s<=quantile(sim$s,0.70)) else NULL; expo<-if(est=="adjusted") list(s=sim$s,dspill=sim$dspill) else NULL
    M[r,]<-tryCatch(estimate(sim$y,a,keep,expo),error=function(e) rep(NA,4))}
  M<-M[stats::complete.cases(M),,drop=FALSE]; c(bias=mean(M[,1])-delta, rmse=sqrt(mean((M[,1]-delta)^2)), cover=mean(M[,2]<=delta & M[,3]>=delta), reject=mean(M[,4]<0.05))}
NREP<-as.integer(Sys.getenv("NREP","1000")); DELTA<-log(0.5); CSTR<-0.35; POOL<-6000
SEEDS <- c(20260610, 101, 202, 303, 404, 505, 606, 707)   # the first is the main engine's own seed
rows<-list()
for(sd in SEEDS){ set.seed(sd); A<-vapply(seq_len(POOL),function(.) rand_alloc(),integer(n))
  bal<-apply(A,2,function(a) sum(abs(colMeans(covmat[a==1,,drop=FALSE])-colMeans(covmat[a==0,,drop=FALSE])))); leak<-2*colSums(A*(G%*%(1-A)))
  SRp<-seq_len(POOL); CRRp<-order(rank(bal)+rank(leak))[1:40]
  for(dn in c("SR","CRR")){pool<-if(dn=="SR") SRp else CRRp
    for(est in c("naive","corezone","adjusted")){ r<-cell(A,pool,est,DELTA,CSTR,NREP); r0<-cell(A,pool,est,0,CSTR,NREP)
      rows[[length(rows)+1]]<-data.frame(seed=sd,design=dn,estimator=est,mean_leakage=mean(leak[pool]),mean_imbalance=round(mean(bal[pool]),3),bias=round(r["bias"],3),rmse=round(r["rmse"],3),cover=round(r["cover"],3),typeI=round(r0["reject"],3),power=round(r["reject"],3),row.names=NULL)
      cat(sprintf("seed %-9d %-4s %-9s leak %.3g imb %.3f bias %+.3f rmse %.3f cover %.3f typeI %.3f\n",sd,dn,est,mean(leak[pool]),mean(bal[pool]),r["bias"],r["rmse"],r["cover"],r0["reject"]))}}}
R<-do.call(rbind,rows); write.csv(R,file.path(BASE,"PROPOSED_pool_seed_stability_MAP.csv"),row.names=FALSE)
cat("\n-- between-pool spread (8 independent candidate pools) --\n")
agg<-aggregate(cbind(bias,cover,rmse,typeI)~design+estimator,R,function(x) c(min=min(x),mean=mean(x),max=max(x),sd=sd(x)))
print(agg); cat("\nwrote PROPOSED_pool_seed_stability_MAP.csv\n")
