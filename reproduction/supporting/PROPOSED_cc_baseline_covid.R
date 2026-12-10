#!/usr/bin/env Rscript
# ============================================================================
# REAL directional-contagion testbed: early-2020 COVID-19 spread across the 64
# Louisiana parishes (JHU CSSE county series, cumulative cases to 2020-04-15).
# Replaces the synthetic TCE-plume testbed with a REAL directional contagion:
# COVID introductions flowed from the New Orleans metro hub (Orleans/Jefferson)
# outward, a textbook source->sink structure. Uses the manuscript's OWN directed
# production-attraction gravity flux (S_i = infected mass, R_j = susceptible mass;
# F_{i->j} = S_i R_j / d^2), so the directed metric is exercised on real data.
# As in any OC study the geography/population/baseline incidence are REAL; the
# community-randomized WASH/NPI/vaccine intervention and its effect are simulated.
# Same estimand, OC engine and estimators as the other testbeds. Base R only.
# Public data: JHU CSSE COVID-19 (https://github.com/CSSEGISandData/COVID-19).
# ============================================================================
suppressWarnings(suppressMessages({ library(stats) }))
set.seed(20260614)
OUT <- Sys.getenv("CCR_OUT", ".")
CSV <- Sys.getenv("CCR_COVID_CSV", "data/covid_louisiana_parishes.csv")
v <- read.csv(CSV, stringsAsFactors=FALSE)
v <- v[is.finite(v$pop) & v$pop>0 & is.finite(v$p0) & v$p0>0 & v$p0<1, ]
n <- nrow(v)
v$strat <- as.integer(v$lat >= median(v$lat)) + 1L          # 2 strata (north/south)
v$N <- 800L                                                  # hypothetical per-parish survey sample
cat(sprintf("REAL COVID testbed: %d Louisiana parishes | attack p0 %.5f-%.5f | hub: %s\n",
            n, min(v$p0), max(v$p0), v$parish[which.max(v$p0*v$pop)]))

# ---- geometry (haversine) ----
hav <- function(la1,lo1,la2,lo2){R<-6371;t<-pi/180;dp<-(la2-la1)*t;dl<-(lo2-lo1)*t
  a<-sin(dp/2)^2+cos(la1*t)*cos(la2*t)*sin(dl/2)^2;2*R*asin(pmin(1,sqrt(a)))}
D<-matrix(0,n,n);for(i in 1:n)for(j in 1:n)if(i!=j)D[i,j]<-hav(v$lat[i],v$lon[i],v$lat[j],v$lon[j])
Dfloor<-pmax(D,5);diag(Dfloor)<-Inf                          # 5 km floor

# ---- DIRECTED production-attraction flux (manuscript Eq.): S_i export, R_j attraction ----
S <- v$p0*v$pop                                              # production: infected mass (export capacity)
R <- v$pop*(1-v$p0)                                          # attraction: susceptible mass
K <- outer(S,R)/(Dfloor^2); diag(K) <- 0                     # directed flux i->j (asymmetric: K_ij != K_ji)
Gsym <- 0.5*(K+t(K))                                         # direction-blind (symmetric) leakage kernel
kappa_in <- 0.5*colSums(K); kappa_in[kappa_in<=0] <- 1

# ---- candidate pool: stratified-balanced random allocations ----
strata<-split(seq_len(n),v$strat)
ralloc<-function(){a<-integer(n);for(ix in strata)a[ix]<-sample(rep(c(1L,0L),length.out=length(ix)));a}
POOL<-6000; A<-vapply(seq_len(POOL),function(.) ralloc(),integer(n))

# ---- metrics: covariate balance; SYMMETRIC leakage; DIRECTED net-flux imbalance ----
zc<-function(z)(z-mean(z))/sd(z); cov2<-cbind(zc(v$p0),zc(log(v$pop)))
bal<-apply(A,2,function(a)sum(abs(colMeans(cov2[a==1,,drop=FALSE])-colMeans(cov2[a==0,,drop=FALSE]))))
sym_leak<-2*colSums(A*(Gsym%*%(1-A)))
dir_imbal<-apply(A,2,function(a){T<-a==1;C<-a==0;abs(sum(K[T,C,drop=FALSE])-sum(K[C,T,drop=FALSE]))})
dir_tot  <-apply(A,2,function(a){T<-a==1;C<-a==0;sum(K[T,C,drop=FALSE])+sum(K[C,T,drop=FALSE])})
ELITE<-40
SR<-seq_len(POOL); CR<-which(bal<=quantile(bal,0.25))
CRRsym<-order(rank(bal)+rank(sym_leak))[1:ELITE]
CRRdir<-order(rank(bal)+rank(dir_imbal))[1:ELITE]
CCpool<-order(rank(sym_leak))[1:ELITE]
cat(sprintf('CC diagnostics: total flux=%.3g imbalance=%.3f\n', mean(sym_leak[CCpool]), mean(bal[CCpool])))
write.csv(data.frame(design="CC", mean_total_cross_arm_flux=mean(sym_leak[CCpool]), mean_covariate_imbalance=mean(bal[CCpool])),
          file.path(OUT, "PROPOSED_cc_baseline_covid_diagnostics.csv"), row.names=FALSE)  # 2026-09-05 (harness G2/G9)
NET <- rowSums(K)-colSums(K)                                  # net directional flux per parish
cat(sprintf("dominant net SOURCE: %s ; dominant net SINK: %s\n", v$parish[which.max(NET)], v$parish[which.min(NET)]))
cat(sprintf("mean |L(T->C)-L(C->T)| (net imbalance): SR=%.3g CR=%.3g CRR_sym=%.3g CRR_dir=%.3g\n",
  mean(dir_imbal[SR]),mean(dir_imbal[CR]),mean(dir_imbal[CRRsym]),mean(dir_imbal[CRRdir])))
cat(sprintf("mean TOTAL cross-arm flux (=symmetric leakage; the bias driver): SR=%.3g CR=%.3g CRR_sym=%.3g CRR_dir=%.3g\n",
  mean(sym_leak[SR]),mean(sym_leak[CR]),mean(sym_leak[CRRsym]),mean(sym_leak[CRRdir])))
cat(sprintf("mean covariate imbalance: SR=%.3f CR=%.3f CRR_sym=%.3f CRR_dir=%.3f\n\n",
  mean(bal[SR]),mean(bal[CR]),mean(bal[CRRsym]),mean(bal[CRRdir])))

# ---- DGP under directional partial interference; OC engine ----
lg<-function(p)log(p/(1-p)); ex<-function(z)1/(1+exp(-z))
simulate<-function(a,delta,cstr){eta0<-lg(v$p0)+delta*a
  crossK<-K*outer(a,a,function(s,t)as.numeric(s!=t)); inflow<-colSums(crossK); s<-1-exp(-inflow/kappa_in)
  etabar<-ifelse(inflow>0,colSums(crossK*eta0)/inflow,eta0); eta<-(1-cstr*s)*eta0+(cstr*s)*etabar
  lbar<-ifelse(inflow>0,colSums(crossK*lg(v$p0))/inflow,lg(v$p0))
  # 2026-09-06: the blend expands to logit(p_i)=logit(p0_i)+c*s*(lbar-logit(p0_i))+delta*[a-2*c*s*a+c*s],
  # so the adjusted estimator needs s, arm:s and the baseline differential; the arm main effect is delta at s=0.
  list(y=rbinom(n,v$N,ex(eta)),B=s,spill=lbar,s=s,dspill=s*(lbar-lg(v$p0)))}
estimate<-function(yv,a,keep=NULL,expo=NULL){df<-data.frame(y=yv,N=v$N,arm=a,strat=factor(v$strat),p0=qlogis(v$p0))
  if(!is.null(expo)){df$s<-expo$s; df$dspill<-expo$dspill}; if(!is.null(keep))df<-df[keep,]; if(length(unique(df$arm))<2)return(rep(NA,4))
  tm<-c("arm",if(length(unique(df$strat))>=2)"strat","p0",if(!is.null(expo))c("s","arm:s","dspill"))
  f<-tryCatch(suppressWarnings(glm(reformulate(tm,response="cbind(y, N - y)"),binomial,df)),error=function(e)NULL)
  if(is.null(f)||!"arm"%in%rownames(summary(f)$coefficients))return(rep(NA,4))
  s<-summary(f)$coefficients;e<-s["arm","Estimate"];se<-s["arm","Std. Error"];c(e,e-1.96*se,e+1.96*se,s["arm","Pr(>|z|)"])}
run_oc<-function(delta,cstr,nrep){des<-list(CC=CCpool);acc<-list()
  for(dn in names(des)){pool<-des[[dn]]
    for(en in c("naive","corezone","adjusted")){M<-matrix(NA_real_,nrep,4)
      for(r in 1:nrep){a<-A[,pool[sample(length(pool),1)]];sim<-simulate(a,delta,cstr)
        keep<-if(en=="corezone")which(sim$B<=quantile(sim$B,0.70))else NULL
        expo<-if(en=="adjusted")list(s=sim$s,dspill=sim$dspill)else NULL
        M[r,]<-tryCatch(estimate(sim$y,a,keep,expo),error=function(e)rep(NA,4))}
      M<-M[stats::complete.cases(M),,drop=FALSE]
      acc[[paste(dn,en)]]<-data.frame(design=dn,estimator=en,bias=mean(M[,1])-delta,
        rmse=sqrt(mean((M[,1]-delta)^2)),cover=mean(M[,2]<=delta&M[,3]>=delta),reject=mean(M[,4]<0.05))}}
  do.call(rbind,acc)}

NREP<-as.integer(Sys.getenv("NREP","2500")); DELTA<-log(0.5); CSTR<-as.numeric(Sys.getenv("CSTR","0.35"))
oc0<-run_oc(0,CSTR,NREP); oc1<-run_oc(DELTA,CSTR,NREP)
oc<-merge(oc1[,c("design","estimator","bias","rmse","cover","reject")],oc0[,c("design","estimator","reject")],by=c("design","estimator"),suffixes=c("","_0"))
names(oc)[names(oc)=="reject"]<-"power"; names(oc)[names(oc)=="reject_0"]<-"typeI"
for(cc in c("bias","rmse","cover","power","typeI"))oc[[cc]]<-round(oc[[cc]],3)
oc$design <- "CC"; oc <- oc[order(oc$estimator), ]  # design label as deposited (2026-09-05)
cat(sprintf("=== REAL COVID DIRECTIONAL TESTBED (Louisiana parishes): OC (nrep=%d, c=%.2f, delta=%.3f) ===\n",NREP,CSTR,DELTA))
print(oc[,c("design","estimator","bias","rmse","cover","typeI","power")],row.names=FALSE)
write.csv(oc,file.path(OUT,"PROPOSED_cc_baseline_covid_oc.csv"),row.names=FALSE)


cat("CC run complete\n")
