#!/usr/bin/env Rscript
# ============================================================================
# Public-data edition (Statistics in Medicine submission archive); runs on public data only.
# THIRD operating-characteristics testbed on a REAL connected system, a DIFFERENT
# disease and spatial scale: the 2017-2018 Yemen cholera outbreak by GOVERNORATE.
#
# Real data: WHO / Yemen MoH cholera line-list aggregated to governorate (publicly
# distributed via the Humanitarian Data Exchange; cumulative cases + attack rate per
# 1000 at outbreak end, 2018-02-18). Cholera spreads at this scale through HUMAN
# MOBILITY and shared water systems; the kernel below models only the mobility route, the same gravity
# mechanism the manuscript already models, now exercised on REAL incidence at a
# governorate (not village) scale and a waterborne (not vector-borne) disease.
#
# As in any operating-characteristics study, the GEOGRAPHY, CONNECTIVITY and BASELINE
# RISK are real; the treatment assignment and effect are simulated (a hypothetical
# governorate-cluster-randomized WASH / oral-cholera-vaccine trial -- a real CRT design
# class). Same estimand, OC engine and estimators as the malaria testbed. Base R only.
# NO reference to any unpublished work; data cited to its public humanitarian source.
# ============================================================================
set.seed(20260614)
# Portable paths: the public Yemen cholera data ship in supporting/data/ (run this script from supporting/).
# Override with CCR_CHOLERA_CSV / CCR_OUT if needed.
OUT  <- Sys.getenv("CCR_OUT", "."); dir.create(OUT, showWarnings=FALSE, recursive=TRUE)  # 2026-09-05 (harness G1): do not fail at the write step
CHOL <- Sys.getenv("CCR_CHOLERA_CSV", "data/yemen_cholera_governorate.csv")

# ---- approximate governorate centroids (public geography; decimal degrees) ----
cen <- read.csv(text="gov,lat,lon
Amran,15.66,43.94
Al Mahwit,15.47,43.55
Al Dhale'e,13.70,44.73
Hajjah,15.69,43.60
Sana'a,15.40,44.20
Dhamar,14.55,44.40
Abyan,13.64,46.20
Al Hudaydah,14.80,43.00
Al Bayda,14.17,45.30
Amanat Al Asimah,15.35,44.21
Raymah,14.68,43.71
Al Jawf,16.60,45.00
Lahj,13.40,44.88
Aden,12.79,45.04
Ibb,13.97,44.18
Taizz,13.58,44.02
Marib,15.42,45.33
Sa'ada,16.94,43.76
Al Maharah,16.40,51.50
Shabwah,14.80,46.80", stringsAsFactors=FALSE, check.names=FALSE)
names(cen) <- c("gov","lat","lon")

# ---- load real cholera data, take the cumulative end-of-outbreak snapshot ----
raw <- read.csv(CHOL, stringsAsFactors=FALSE, check.names=FALSE)
last <- max(raw$Date); snap <- raw[raw$Date==last, ]
snap <- snap[snap$Governorate %in% cen$gov, ]
m <- merge(snap, cen, by.x="Governorate", by.y="gov")
AR <- as.numeric(m[["Attack Rate (per 1000)"]]); CS <- as.numeric(m[["Cases"]])
v <- data.frame(gov=m$Governorate, lat=m$lat, lon=m$lon,
                p0  = AR/1000,                                  # real cumulative attack proportion = baseline risk
                pop = pmax(CS*1000/pmax(AR,1e-6), 5e4),         # implied governorate population (mobility mass)
                stringsAsFactors=FALSE)
v <- v[is.finite(v$p0) & v$p0>0 & v$p0<0.5, ]
v$strat <- as.integer(v$lat >= median(v$lat)) + 1L              # 2 strata (north/south) for blocked allocation
v$N <- 800L                                                     # hypothetical per-governorate survey sample
n <- nrow(v)
cat(sprintf("REAL Yemen cholera testbed: %d governorates | baseline attack-proportion %.4f-%.4f | end %s\n",
            n, min(v$p0), max(v$p0), last))

# ---- gravity-mobility contamination kernel on REAL centroids + implied populations ----
hav <- function(la1,lo1,la2,lo2){ R<-6371; toR<-pi/180; dphi<-(la2-la1)*toR; dl<-(lo2-lo1)*toR
  a<-sin(dphi/2)^2+cos(la1*toR)*cos(la2*toR)*sin(dl/2)^2; 2*R*asin(pmin(1,sqrt(a))) }
D <- matrix(0,n,n); for(i in 1:n) for(j in 1:n) if(i!=j) D[i,j]<-hav(v$lat[i],v$lon[i],v$lat[j],v$lon[j])
Dfloor <- pmax(D, 5); diag(Dfloor) <- Inf                       # 5 km floor
G <- outer(v$pop, v$pop)/(Dfloor^2); diag(G) <- 0               # mobility gravity F_ij = pop_i pop_j / d^2 (manuscript's model)
kappa <- 0.5*rowSums(G); kappa[kappa<=0] <- 1

# ---- candidate pool, metrics, designs (SR / CR / CRR), as in the malaria testbed ----
strata <- split(seq_len(n), v$strat)
ralloc <- function(){ a<-integer(n); for(idx in strata) a[idx]<-sample(rep(c(1L,0L),length.out=length(idx))); a }
POOL <- 6000; A <- vapply(seq_len(POOL), function(.) ralloc(), integer(n))
zc <- function(z)(z-mean(z))/sd(z); cov2 <- cbind(zc(v$p0), zc(log(v$pop)))
bal <- apply(A,2,function(a) sum(abs(colMeans(cov2[a==1,,drop=FALSE])-colMeans(cov2[a==0,,drop=FALSE]))))
leak <- 2*colSums(A*(G%*%(1-A)))
SR<-seq_len(POOL); CR<-which(bal<=quantile(bal,0.25)); CRR<-order(rank(bal)+rank(leak))[1:40]
cat(sprintf("mean mobility leakage: SR=%.3g CR=%.3g CRR=%.3g | imbalance: SR=%.3f CR=%.3f CRR=%.3f\n",
            mean(leak[SR]),mean(leak[CR]),mean(leak[CRR]), mean(bal[SR]),mean(bal[CR]),mean(bal[CRR])))
write.csv(data.frame(design=c("SR","CR","CRR"), mean_mobility_leakage=c(mean(leak[SR]),mean(leak[CR]),mean(leak[CRR])),
  mean_covariate_imbalance=c(mean(bal[SR]),mean(bal[CR]),mean(bal[CRR]))),
  file.path(OUT,"PROPOSED_third_trial_diagnostics.csv"), row.names=FALSE)  # 2026-09-05 (harness G2/G9)

logit<-function(p)log(p/(1-p)); expit<-function(z)1/(1+exp(-z))
simulate<-function(a,delta,cstr){ eta0<-logit(v$p0)+delta*a
  crossG<-G*outer(a,a,function(s,t)as.numeric(s!=t)); E<-rowSums(crossG); s<-1-exp(-E/kappa)
  etabar<-ifelse(E>0,(crossG%*%eta0)[,1]/E,eta0); eta<-(1-cstr*s)*eta0+(cstr*s)*etabar
  lbar<-ifelse(E>0,(crossG%*%logit(v$p0))[,1]/E,logit(v$p0))
  # 2026-09-06: the blend expands to logit(p_i)=logit(p0_i)+c*s*(lbar-logit(p0_i))+delta*[a-2*c*s*a+c*s],
  # so the adjusted estimator needs s, arm:s and the baseline differential; the arm main effect is delta at s=0.
  list(y=rbinom(n,v$N,expit(eta)),B=s,spill=lbar,s=s,dspill=s*(lbar-logit(v$p0))) }
estimate<-function(yv,a,keep=NULL,expo=NULL){ df<-data.frame(y=yv,N=v$N,arm=a,strat=factor(v$strat),p0=qlogis(v$p0))
  if(!is.null(expo)){df$s<-expo$s; df$dspill<-expo$dspill}; if(!is.null(keep))df<-df[keep,]; if(length(unique(df$arm))<2)return(rep(NA,4))
  tm<-c("arm",if(length(unique(df$strat))>=2)"strat","p0",if(!is.null(expo))c("s","arm:s","dspill"))
  fit<-tryCatch(suppressWarnings(glm(reformulate(tm,response="cbind(y, N - y)"),binomial,df)),error=function(e)NULL)
  if(is.null(fit)||!"arm"%in%rownames(summary(fit)$coefficients))return(rep(NA,4))
  s<-summary(fit)$coefficients; e<-s["arm","Estimate"];se<-s["arm","Std. Error"]; c(e,e-1.96*se,e+1.96*se,s["arm","Pr(>|z|)"]) }
run_oc<-function(delta,cstr,nrep){ des<-list(SR=SR,CR=CR,CRR=CRR); acc<-list()
  for(dn in names(des)){ pool<-des[[dn]]
    for(en in c("naive","corezone","adjusted")){ M<-matrix(NA_real_,nrep,4)
      for(r in 1:nrep){ a<-A[,pool[sample(length(pool),1)]]; sim<-simulate(a,delta,cstr)
        keep<-if(en=="corezone")which(sim$B<=quantile(sim$B,0.70))else NULL; expo<-if(en=="adjusted")list(s=sim$s,dspill=sim$dspill)else NULL
        M[r,]<-tryCatch(estimate(sim$y,a,keep,expo),error=function(e)rep(NA,4)) }
      M<-M[stats::complete.cases(M),,drop=FALSE]
      acc[[paste(dn,en)]]<-data.frame(design=dn,estimator=en,bias=mean(M[,1])-delta,rmse=sqrt(mean((M[,1]-delta)^2)),
        cover=mean(M[,2]<=delta&M[,3]>=delta),reject=mean(M[,4]<0.05)) } }
  do.call(rbind,acc) }

NREP<-as.integer(Sys.getenv("NREP","1000")); DELTA<-log(0.5); CSTR<-as.numeric(Sys.getenv("CSTR","0.35"))
oc0<-run_oc(0,CSTR,NREP); oc1<-run_oc(DELTA,CSTR,NREP)
oc<-merge(oc1[,c("design","estimator","bias","rmse","cover","reject")],oc0[,c("design","estimator","reject")],by=c("design","estimator"),suffixes=c("","_0"))
names(oc)[names(oc)=="reject"]<-"power"; names(oc)[names(oc)=="reject_0"]<-"typeI"
for(cc in c("bias","rmse","cover","power","typeI"))oc[[cc]]<-round(oc[[cc]],3)
oc$design<-factor(oc$design,levels=c("SR","CR","CRR")); oc<-oc[order(oc$estimator,oc$design),]
cat(sprintf("\n=== THIRD TESTBED (REAL Yemen cholera, governorate): OC by design (nrep=%d, c=%.2f) ===\n",NREP,CSTR))
print(oc[,c("design","estimator","bias","rmse","cover","typeI","power")],row.names=FALSE)
write.csv(oc,file.path(OUT,"PROPOSED_third_trial_oc.csv"),row.names=FALSE)
cat("\n=== contamination sweep (core-zone coverage by design) ===\n")
# 2026-09-06 (harness G12): reuse the primary run at c=CSTR so the shared column carries one number.
sw<-do.call(rbind,lapply(c(0,0.1,0.2,0.35,0.5),function(cc){o<-if(isTRUE(all.equal(cc,CSTR))) oc1 else run_oc(DELTA,cc,NREP);o<-o[o$estimator=="corezone",]
  data.frame(c=cc,SR=round(o$cover[o$design=="SR"],3),CR=round(o$cover[o$design=="CR"],3),CRR=round(o$cover[o$design=="CRR"],3))}))
write.csv(sw,file.path(OUT,"PROPOSED_third_trial_sweep.csv"),row.names=FALSE)  # 2026-09-05 (harness G15): Table 8 now has a deposited artifact
print(sw,row.names=FALSE)
cat("\nwrote PROPOSED_third_trial_oc.csv and PROPOSED_third_trial_sweep.csv\n")
