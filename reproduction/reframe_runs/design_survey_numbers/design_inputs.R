# Run at package root. Recreate the effect of post-allocation site exclusion on the tilt.
# From validation/BMC_2026-12-04/citations/main_af1_regression/design_inputs.R (4 December 2026). Claude (Opus 5.5),
# 7 December 2026: only the output folder changed, to reframe_runs/design_survey_numbers/out.
root <- normalizePath("."); out <- file.path(root,"reframe_runs/design_survey_numbers/out"); dir.create(out,showWarnings=FALSE)
Sys.setenv(CCR_CACHE=file.path(root,"cache"),CCR_OUT=tempdir(),CCR_VARSTRUCT="iid")
native <- function(f,range) { e <- new.env(); eval(parse(text=readLines(f)[range]),e); e }
S <- native("reframe_runs/step2/icc_site_step2.R",12:54)
C <- native("reframe_runs/step2/icc_objectives_step2.R",19:83)
exposure <- function(E,a){ X <- E$G*(outer(a,a,"!=")); e <- rowSums(X); s <- -expm1(-e/E$kappa)
 b <- qlogis(E$v$p0); b0 <- b+0.35*s*(drop(X%*%b)/e-b); list(s=s,b=b,y=b0) }
est <- function(E,j) {
 a <- E$A_ds[,j]; cl <- E$CL[,j]; ex <- exposure(E,a)
 q <- ex$s <= quantile(ex$s,0.7)
 bias <- function(q) {
 d <- data.frame(y=ex$y[q],b=ex$b[q],a=a[q],cl=cl[q],strat=factor(E$v$strat[q],levels=unique(E$v$strat)))
 both <- all(tapply(d$a,d$strat,function(x) length(unique(x)))==2)
 agg <- aggregate(cbind(y,b,a)~cl+strat,d,mean)
 if (sum(agg$a==0)<2 || sum(agg$a==1)<2) return(NA_real_)
 fit <- lm(reformulate(c("a",if(both && nlevels(droplevels(agg$strat))>=2)"strat","b"),"y"),agg)
 if (df.residual(fit)<1L) return(NA_real_)
 unname(coef(fit)["a"]) }
 c(exposure=mean(ex$s),naive=bias(rep(TRUE,length(a))),corezone=bias(q))
}
one <- vapply(seq_len(ncol(C$A_ds)),function(j) est(C,j),numeric(3))
pool <- do.call(rbind,lapply(names(C$pools),function(p) {
 idx <- C$pools[[p]]; part <- C$part[idx]
 wt <- if(p=="SR-FULLmix") as.numeric(C$mix[part])/sum(C$mix)/as.numeric(table(part)[part]) else rep(1/length(idx),length(idx))
 ok <- is.finite(one["corezone",idx])
 data.frame(pool=p,exposure=weighted.mean(one["exposure",idx],wt),naive=weighted.mean(one["naive",idx],wt),
            corezone=weighted.mean(one["corezone",idx][ok],wt[ok]),estimable=sum(ok),allocations=length(idx))
}))
old <- read.csv("reframe_runs/armswap_check/out/pools_complement_tilt_noisefree.csv")
stopifnot(max(abs(pool$naive-old$nf_null_drawn[match(pool$pool,old$pool)]))<1e-12)
write.csv(pool,file.path(out,"cluster_exposure_tilt.csv"),row.names=FALSE)
# Exposure average and flux use the actual site-candidate pools.
site_ex <- apply(S$A,2,function(a){x<-exposure(S,a);c(s=mean(x$s),
  null=coef(lm(x$y~a+factor(S$v$strat)+x$b))[2])})
sites <- do.call(rbind,lapply(c("SR","CR","CRR"),function(p) { ix<-S[[paste0(p,"_pool")]]
 data.frame(pool=p,exposure=mean(site_ex[1,ix]),flux=mean(S$contam_vec[ix]),sd_null=sd(site_ex[2,ix]),n=length(ix))}))
write.csv(sites,file.path(out,"site_exposure_tilt.csv"),row.names=FALSE)
pr<-as.data.frame(readRDS("cache/map_pr_uganda.rds")); if(is.null(pr$prev)) pr$prev<-pr$positive/pr$examined
pr<-within(pr,key<-paste(round(latitude,3),round(longitude,3)))
r<-pr[with(pr,is.finite(year_start)&year_start>=2009&is.finite(latitude)&is.finite(longitude)&is.finite(examined)&examined>0&is.finite(prev)),]
g<-do.call(rbind,lapply(split(r,r$key),function(d) data.frame(key=d$key[1],mass=sum(d$examined),prev=weighted.mean(d$prev,d$examined))))
u<-r[r$key%in%g$key[g$mass>=30&g$prev>0&g$prev<1],]; cols<-c("key","site_name","month_start","year_start","month_end","year_end","lower_age","upper_age","examined","positive","method","citation1")
write.csv(u[,cols],file.path(out,"eligible_survey.csv"),row.names=FALSE)
write.csv(data.frame(total=nrow(pr),eligible=nrow(r),coordinates=nrow(g),below30=sum(g$mass<30),zero=sum(g$mass>=30&g$prev==0),one=sum(g$mass>=30&g$prev==1)),file.path(out,"screening.csv"),row.names=FALSE)
k8 <- C$pools[["SR-K8"]]
keys <- apply(C$A_ds[,k8,drop=FALSE],2,paste,collapse="")
opposite <- k8[match(apply(1-C$A_ds[,k8,drop=FALSE],2,paste,collapse=""),keys)]
same <- vapply(seq_along(k8),function(i) identical(outer(C$CL[,k8[i]],C$CL[,k8[i]],"=="),outer(C$CL[,opposite[i]],C$CL[,opposite[i]],"==")),TRUE)
write.csv(data.frame(index=k8,complement=opposite,partition=C$part[k8],complement_partition=C$part[opposite],same_partition=same),file.path(out,"k8_complements.csv"),row.names=FALSE)
# Direct covariance quadratic forms; exact ratio of means for the sampled allocations.
set.seed(3); pools <- list(SR=sample(S$SR_pool,1500),CR=S$CR_pool,CRR=S$CRR_pool)
types<-c("naive","corezone","adjusted")
vals<-list()
for (r in c(10,50)) for(nm in names(pools)) for(a_type in types) {
 sigma <- 0.5*exp(-S$D/r)+0.5*diag(nrow(S$D))
 vv <- vapply(pools[[nm]],function(j) {
 a<-S$A[,j];ex<-exposure(S,a); X<-cbind(1,a,S$v$strat==2,ex$b)
 if(a_type=="adjusted"){ Xg<-S$G*outer(a,a,"!="); X<-cbind(X,ex$s,ex$s*a,ex$s*(drop(Xg%*%ex$b)/rowSums(Xg)-ex$b)) }
 keep<-if(a_type=="corezone") ex$s<=quantile(ex$s,.70) else rep(TRUE,length(a))
 x<-X[keep,,drop=FALSE];nmom<-solve(crossprod(x));sigma_i<-sigma[keep,keep]
 w<-drop(nmom[2,,drop=FALSE]%*%t(x));trace_residual<-sum(diag(sigma_i))-sum(nmom*t(crossprod(x,sigma_i%*%x)))
 c(sum(w*(sigma_i%*%w)),nmom[2,2]*trace_residual/(nrow(x)-ncol(x)))
 },numeric(2))
 ratio<-mean(vv[1,])/mean(vv[2,])
 vals[[length(vals)+1L]]<-data.frame(range=r,pool=nm,analysis=a_type,n=ncol(vv),ratio=ratio,approx=2*pnorm(-1.96/sqrt(ratio)))
}
write.csv(do.call(rbind,vals),file.path(out,"variance_ratio.csv"),row.names=FALSE)
geometry <- lapply(unique(C$part),function(p) {j<-which(C$part==p)[1];l<-C$CL[,j]; k<-length(unique(l))
 same<-outer(l,l,"==")
 data.frame(partition=p,k=k,d_km=C$D[upper.tri(C$D)&same],minimum_size=min(table(l)),maximum_size=max(table(l)))})
write.csv(do.call(rbind,geometry),file.path(out,"cluster_geometry.csv"),row.names=FALSE)
write.csv(data.frame(metric=names(C$wmet),weight=unname(C$wmet)),file.path(out,"composite_weights.csv"),row.names=FALSE)
