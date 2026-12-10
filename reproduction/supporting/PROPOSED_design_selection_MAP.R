#!/usr/bin/env Rscript
# ============================================================================
# Public-data edition (Statistics in Medicine submission archive); runs on public data only.
# The 10-metric DESIGN-SELECTION pipeline on PUBLIC Malaria Atlas Project (MAP)
# Uganda Pf survey geography, using the metric definitions stated in Section 3
# of the manuscript. Produces the four public
# design-selection figures (_MAP) + the full metric matrix + the selected design.
#
# PUBLIC-DATA SUBSTITUTIONS (documented): MAP survey points (getPR); elevation via
# elevatr/AWS terrain (cached, synthetic fallback); areakm2 via Voronoi tessellation;
# water proximity = elevation-based wetness proxy (no rnaturalearth); strata = 2
# latitude bands (coded county 1/3 as a two-stratum split);
# hhDensity = examined; mrate_5 = 100*prevalence.
# 2026-09-05: input FROZEN (cache/map_pr_uganda.rds + cache/map_elev.rds; sites also deposited as
# data/map_uganda_sites_frozen_20260905.csv, 57 sites, strata 29/28, identical to the June geography).
# Audit D2 applied: the Persistence-Gap point cloud is now in kilometers on all three axes (see below).
# DESIGN SPACE (as specified in Section 3.1 of the manuscript): clusters formed WITHIN each stratum; per-stratum m clusters >=4 & even
# => total K in {8,12,16} (minclust=8, maxclust=16 for n=57). 5 methods x 3 K, singleton-free.
# COMPUTATIONAL SETTINGS (public version, for tractability; documented): null sampled (NNULL=1000),
# balanced splits per configuration sampled (NSPLIT<=50), bootstrap=6.
#
# base R + cluster, sf, spdep, mgcv, TDA, ggplot2, ggradar, viridis, elevatr.
# ============================================================================
set.seed(20260614)
suppressWarnings(suppressMessages({
  library(cluster); library(sf); library(spdep); library(mgcv); library(TDA)
  library(ggplot2); library(dplyr); library(tidyr); library(stringr); library(ggradar)
}))
BASE <- Sys.getenv("CCR_OUT", ".")
CACHE <- Sys.getenv("CCR_CACHE", "cache"); dir.create(CACHE, showWarnings=FALSE, recursive=TRUE); dir.create(BASE, showWarnings=FALSE, recursive=TRUE); FIGS <- Sys.getenv("CCR_FIGS", "figures"); dir.create(FIGS, showWarnings=FALSE, recursive=TRUE)
sf_use_s2(FALSE)

# ---------------- 1. PUBLIC MAP GEOGRAPHY ----------------
suppressMessages(suppressWarnings(library(malariaAtlas)))
rds <- file.path(CACHE, "map_pr_uganda.rds")
if (file.exists(rds)) pr <- readRDS(rds) else { pr <- suppressMessages(getPR(country="Uganda", species="Pf")); dir.create(dirname(rds),showWarnings=FALSE,recursive=TRUE); saveRDS(pr,rds) }
if (is.null(pr$prev)) pr$prev <- pr$positive/pr$examined
w <- pr[is.finite(pr$year_start)&pr$year_start>=2009&is.finite(pr$latitude)&is.finite(pr$longitude)&is.finite(pr$examined)&pr$examined>0&is.finite(pr$prev), c("latitude","longitude","examined","prev")]
names(w) <- c("lat","lon","mass","prev"); w$key <- paste(round(w$lat,3),round(w$lon,3))
w <- do.call(rbind, lapply(split(w,w$key), function(g) data.frame(lat=g$lat[1],lon=g$lon[1],mass=sum(g$mass),prev=sum(g$prev*g$mass)/sum(g$mass))))
w <- w[w$mass>=30 & w$prev>0 & w$prev<1, ]; n <- nrow(w)
cat(sprintf("PUBLIC MAP geography: %d sites\n", n))

# elevation (elevatr, cached; synthetic fallback documented)
elev_rds <- file.path(CACHE, "map_elev.rds")
elevation <- tryCatch({
  if (file.exists(elev_rds)) readRDS(elev_rds) else {
    suppressMessages(suppressWarnings(library(elevatr)))
    ep <- get_elev_point(data.frame(x=w$lon,y=w$lat), prj="EPSG:4326", src="aws", z=6)
    e <- as.numeric(ep$elevation); saveRDS(e, elev_rds); e }
}, error=function(e) NULL)
if (is.null(elevation) || any(!is.finite(elevation))) { # synthetic fallback: DISABLED by default (2026-09-05)
  if (Sys.getenv("CCR_ALLOW_SYNTH_ELEV","0") != "1") stop("Elevation unavailable and the synthetic fallback is disabled: the Persistence Gap must not be computed on invented elevation. Restore cache/map_elev.rds, or set CCR_ALLOW_SYNTH_ELEV=1 for a documented diagnostic run only.")
  elevation <- 1000 + 600*scale(w$lat)[,1] + 300*scale(w$lon)[,1]; cat("NOTE: synthetic elevation fallback used\n") }

# build geo_data with all columns the metric functions consume
gd <- data.frame(
  village_code = as.character(seq_len(n)), village_long = w$lon, village_lat = w$lat,
  elevation = as.numeric(elevation), mrate_5 = 100*w$prev, hhDensity = w$mass,
  county = ifelse(w$lat >= median(w$lat), 3L, 1L), stringsAsFactors = FALSE)
saveRDS(list(gd = gd), file.path(CACHE, "ds_foundation.rds"))   # 2026-09-05: the inference ablation reads this; previously nothing wrote it
# water-proximity proxy from elevation (low elevation = wetter); documented public substitution
wp <- 1 - (rank(gd$elevation)-1)/(n-1)                       # 0..1, higher = closer to water
gd$water_prox <- wp; gd$BordersWater <- as.integer(wp >= median(wp))
gd$int_lat_water <- as.numeric(scale(gd$village_lat)) * wp
gd$int_elev_water <- as.numeric(scale(gd$elevation)) * wp
gd$log_hh <- log(gd$hhDensity)
rownames(gd) <- gd$village_code

# Voronoi tessellation for areakm2 + Euler polygons — projected to UTM 36N (Uganda) so areas are metric
pts <- st_transform(st_as_sf(gd, coords=c("village_long","village_lat"), crs=4326), 32636)
hull <- st_buffer(st_convex_hull(st_union(pts)), 20000)      # 20 km buffer (meters)
vor <- st_collection_extract(st_voronoi(st_union(pts), envelope=st_as_sfc(st_bbox(hull))), "POLYGON")
vor <- st_sf(geometry=st_intersection(vor, hull))
mm <- st_within(pts, vor, sparse=FALSE)                      # match each point to its containing cell
cellidx <- apply(mm, 1, function(r){ wi<-which(r); if(length(wi)) wi[1] else NA })
map <- vor[cellidx, ]; map$village_code <- gd$village_code   # sf polygons for calc_euler, point-ordered
gd$areakm2 <- as.numeric(st_area(map)) / 1e6
gd$areakm2[!is.finite(gd$areakm2)] <- median(gd$areakm2, na.rm=TRUE)
# --- Persistence-Gap point cloud: audit D2, fixed 2026-09-05 ---
# The homology cloud was unprojected degrees concatenated with metres, so elevation supplied 99.99% of the
# squared pairwise distance on this geography and the horizontal geometry the metric describes could not form
# features. All three axes now share one unit, kilometers: easting/northing from the UTM 36N projection the
# Voronoi step already uses, and elevation / 1000. ripsDiag maxscale=5 therefore now means 5 km.
# CCR_PG_SPACE=degrees rebuilds the pre-fix cloud on identical input, for the before/after record only.
PG_SPACE <- Sys.getenv("CCR_PG_SPACE", "km"); xy_km <- sf::st_coordinates(pts) / 1000
if (PG_SPACE == "km") { geo_3d <- data.frame(pg_x = xy_km[,1], pg_y = xy_km[,2], pg_z = gd$elevation / 1000)
} else { geo_3d <- data.frame(pg_x = gd$village_long, pg_y = gd$village_lat, pg_z = gd$elevation) }   # defective space
geo_3d$village_code <- gd$village_code
# Filtration cap. The shipped engine capped the Rips filtration at maxscale=5 in the cloud's own units, a value tuned
# to the defective space. In kilometers a 5 km (or 20 km) cap leaves an EMPTY loop diagram on at least one arm for
# 100% of stratified splits (measured 2026-09-05 on the frozen 57-site geography), so every gap collapses to zero.
# km mode therefore uses the full filtration (cap = cloud diameter), i.e. the uncapped
# homology computation; only 4% of splits are then empty. degrees mode keeps 5 so the before-run is faithful.
PG_MAXSCALE <- if (PG_SPACE == "km") max(stats::dist(geo_3d[, c("pg_x","pg_y","pg_z")])) else 5
cat(sprintf("Persistence-Gap point cloud space: %s | Rips filtration cap: %.1f\n", PG_SPACE, PG_MAXSCALE))

# Haversine km matrix
hav <- function(la1,lo1,la2,lo2){R<-6371;toR<-pi/180;dphi<-(la2-la1)*toR;dl<-(lo2-lo1)*toR
  a<-sin(dphi/2)^2+cos(la1*toR)*cos(la2*toR)*sin(dl/2)^2;2*R*asin(pmin(1,sqrt(a)))}
global_dist_km <- matrix(0,n,n)
for(i in 1:n) for(j in 1:n) if(i!=j) global_dist_km[i,j]<-hav(gd$village_lat[i],gd$village_long[i],gd$village_lat[j],gd$village_long[j])
rownames(global_dist_km)<-colnames(global_dist_km)<-gd$village_code

balance_covariates <- c("mrate_5","elevation","log_hh","water_prox")

# ---------------- 2. ENSEMBLE WEIGHTING (CRITIC x Shannon x Bootstrap, geo-mean fusion) ----------------
ensemble_weights <- function(D){  # D: rows=schemes, cols=metrics (numeric matrix)
  D <- D[stats::complete.cases(D),,drop=FALSE]; if(nrow(D)<3) return(rep(1/ncol(D),ncol(D)))
  Dn <- apply(D,2,function(x){r<-diff(range(x)); if(r==0) rep(0.5,length(x)) else (x-min(x))/r})
  sigma <- apply(Dn,2,sd); R <- suppressWarnings(cor(Dn)); R[is.na(R)] <- 0
  critic <- sigma * apply(R,2,function(c) sum(1-c)); critic <- critic/sum(critic)
  p <- sweep(Dn,2,colSums(Dn)+1e-9,"/"); ent <- -apply(p*log(p+1e-12),2,sum)/log(nrow(Dn)); dval<-1-ent; entw<-dval/sum(dval)
  B<-250; rv<-matrix(0,B,ncol(D)); for(b in 1:B){idx<-sample(nrow(Dn),replace=TRUE); rk<-apply(Dn[idx,,drop=FALSE],2,function(x) mean(rank(x))); rv[b,]<-rk}
  stab <- 1/(apply(rv,2,var)+1e-6); stabw<-stab/sum(stab)
  wf <- exp((log(pmax(critic,1e-6))+log(pmax(entw,1e-6))+log(pmax(stabw,1e-6)))/3); wf/sum(wf)
}
# covariate weights for the balance metric
covD <- as.matrix(gd[, balance_covariates]); wbal <- ensemble_weights(covD); names(wbal) <- balance_covariates

# ---------------- 3. METRIC FUNCTIONS (the ten-metric suite of Section 3) ----------------
calc_balance <- function(df,weights){ s<-0; for(v in names(weights)){vals<-suppressWarnings(as.numeric(df[[v]]))
  tv<-mean(vals[df$arm=="Treatment"],na.rm=TRUE);cv<-mean(vals[df$arm=="Control"],na.rm=TRUE); if(!is.na(tv)&&!is.na(cv)) s<-s+weights[v]*(tv-cv)^2}; sqrt(s) }
calc_w1_multivariate <- function(df,vars){ vc<-unique(c(vars,"int_lat_water","int_elev_water")); raw<-df[,vc,drop=FALSE]; ok<-complete.cases(raw)
  if(sum(ok)<10) return(NA_real_); sc<-scale(raw[ok,,drop=FALSE]); it<-df$arm=="Treatment"&ok; ic<-df$arm=="Control"&ok; probs<-seq(0,1,length.out=101); s<-0
  for(v in colnames(sc)){qt<-quantile(sc[it[ok],v],probs);qc<-quantile(sc[ic[ok],v],probs); s<-s+mean(abs(qt-qc))}; s/ncol(sc) }
calc_density_symmetry <- function(df){ ad<-function(d){if(nrow(d)==0) return(0); wa<-sum(d$areakm2*(1+abs(d$int_elev_water)),na.rm=TRUE); nrow(d)/wa}
  dt<-ad(df[df$arm=="Treatment",]);dc<-ad(df[df$arm=="Control",]); if(is.na(dt)||is.na(dc)||(dt+dc)==0) return(0); 1-abs(dt-dc)/(dt+dc) }
calc_euler <- function(df,spatial_map){ tryCatch({ m<-merge(spatial_map,df[,c("village_code","arm")],by="village_code")
  tg<-st_union(m[m$arm=="Treatment",]); length(st_cast(tg,"POLYGON")) },error=function(e) NA_real_) }
calc_persistence_gap <- function(df,g3){ ti<-df$village_code[df$arm=="Treatment"];ci<-df$village_code[df$arm=="Control"]
  tc<-as.matrix(g3[g3$village_code%in%ti,c("pg_x","pg_y","pg_z")]);cc<-as.matrix(g3[g3$village_code%in%ci,c("pg_x","pg_y","pg_z")])
  if(nrow(tc)<3||nrow(cc)<3) return(NA_real_); pt<-tryCatch(ripsDiag(tc,maxdimension=1,maxscale=PG_MAXSCALE,library="GUDHI",printProgress=FALSE)$diagram,error=function(e) NULL)
  pc<-tryCatch(ripsDiag(cc,maxdimension=1,maxscale=PG_MAXSCALE,library="GUDHI",printProgress=FALSE)$diagram,error=function(e) NULL)
  if(is.null(pt)||is.null(pc)) return(NA_real_); tryCatch(wasserstein(pt,pc,p=2,dimension=1),error=function(e) NA_real_) }
# NOTE (2026-09-05): UNUSED helper, and NOT the manuscript's Spatial Mixing metric (Eq. 6), which is
# computed inline below. Kept only as a k-nearest-neighbor cross-arm edge share for reference.
knn_cross_arm_edge_share <- function(df){ co<-as.matrix(df[,c("village_long","village_lat")]); if(nrow(co)<4) return(NA_real_)
  nb<-tryCatch(knn2nb(knearneigh(co,k=3)),error=function(e) NULL); if(is.null(nb)) return(NA_real_); A<-nb2mat(nb,style="B",zero.policy=TRUE)
  z<-ifelse(df$arm=="Treatment",1,0); te<-sum(A); if(te==0) return(0); sum(A[z==1,z==0])/te }
calc_vfe <- function(df){ tryCatch({ df$BordersWater<-as.factor(df$BordersWater)
  if(length(unique(df$BordersWater))<2) nm<-gam(mrate_5~s(village_long,village_lat),data=df) else nm<-gam(mrate_5~s(village_long,village_lat)+s(elevation,by=BordersWater),data=df)
  r<-residuals(nm); BIC(lm(r~as.factor(df$cluster_assignment))) },error=function(e) Inf) }
calc_contam_auc_safe <- function(df,dm,n_boot=6){ uc<-unique(df$cluster_assignment)
  bd<-lapply(1:n_boot,function(b) do.call(rbind,lapply(sample(uc,replace=TRUE),function(cl) df[df$cluster_assignment==cl,])))
  prof<-do.call(rbind,lapply(seq(0.5,10,by=0.5),function(dk){bv<-sapply(bd,function(d){a<-d$arm;vc<-as.character(d$village_code);if(length(unique(a))<2)return(NA)
    W<-exp(-dm[vc,vc]/dk);diag(W)<-0;ti<-a=="Treatment";ci<-a=="Control";v<-d$mrate_5
    rt<-as.numeric(W[ti,ci,drop=FALSE]%*%v[ci])/pmax(rowSums(W[ti,ci,drop=FALSE]),1e-6);rc<-as.numeric(W[ci,ti,drop=FALSE]%*%v[ti])/pmax(rowSums(W[ci,ti,drop=FALSE]),1e-6)
    abs(mean(rt,na.rm=TRUE)-mean(rc,na.rm=TRUE))});data.frame(dk=dk,mr=mean(bv,na.rm=TRUE))}))
  if(any(is.na(prof$mr))) return(data.frame(total_auc_risk=0,stability_ratio=1))
  ta<-sum(diff(prof$dk)*(prof$mr[-1]+prof$mr[-length(prof$mr)])/2); data.frame(total_auc_risk=ta,stability_ratio=prof$mr[prof$dk==10]/pmax(prof$mr[prof$dk==2],1e-6)) }
calc_buffer_depth_auc_safe <- function(df,dm,n_boot=6){ uc<-unique(df$cluster_assignment)
  bd<-lapply(1:n_boot,function(b) do.call(rbind,lapply(sample(uc,replace=TRUE),function(cl) df[df$cluster_assignment==cl,])))
  prof<-do.call(rbind,lapply(seq(0.5,5,by=0.5),function(rk){bv<-sapply(bd,function(d){a<-d$arm;vc<-as.character(d$village_code);if(length(unique(a))<2)return(NA)
    dk<-dm[vc,vc];isf<-rowSums((dk<=rk&dk>0)&outer(a,a,"!="))>0;ew<-d$hhDensity*(d$mrate_5/100);sum(ew[isf])/max(sum(ew),1e-6)});data.frame(rk=rk,mf=mean(bv,na.rm=TRUE))}))
  data.frame(frontier_auc_exposure=sum(diff(prof$rk)*(prof$mf[-1]+prof$mf[-length(prof$mf)])/2)) }
calc_mobility_leakage_auc_safe <- function(df,dm,n_boot=6){ uc<-unique(df$cluster_assignment)
  bd<-lapply(1:n_boot,function(b) do.call(rbind,lapply(sample(uc,replace=TRUE),function(cl) df[df$cluster_assignment==cl,])))
  prof<-do.call(rbind,lapply(seq(1,3,by=0.5),function(ev){bv<-sapply(bd,function(d){a<-d$arm;vc<-as.character(d$village_code);if(length(unique(a))<2)return(NA)
    dk<-dm[vc,vc];diag(dk)<-Inf;mass<-d$hhDensity*(d$mrate_5/100);F<-outer(mass,mass,"*")/(dk^ev);ti<-which(a=="Treatment");ci<-which(a=="Control")
    (sum(F[ti,ci])+sum(F[ci,ti]))/max(sum(F[is.finite(F)]),1e-6)});data.frame(ev=ev,ml=mean(bv,na.rm=TRUE))}))
  data.frame(mobility_auc_leakage=sum(diff(prof$ev)*(prof$ml[-1]+prof$ml[-length(prof$ml)])/2)) }

score_design <- function(df){ cr<-calc_contam_auc_safe(df,global_dist_km); c(
  balance=as.numeric(tryCatch(calc_balance(df,wbal),error=function(e) NA)),
  wasser=tryCatch(calc_w1_multivariate(df,balance_covariates),error=function(e) NA),
  euler=tryCatch(calc_euler(df,map),error=function(e) NA),
  persistence_gap=tryCatch(calc_persistence_gap(df,geo_3d),error=function(e) NA),
  vfe=tryCatch(calc_vfe(df),error=function(e) NA),
  density_symmetry=tryCatch(calc_density_symmetry(df),error=function(e) NA),
  contam_auc=cr$total_auc_risk, spatial_mixing=cr$stability_ratio,
  frontier_auc_exposure=tryCatch(calc_buffer_depth_auc_safe(df,global_dist_km)$frontier_auc_exposure,error=function(e) NA),
  mobility_auc_leakage=tryCatch(calc_mobility_leakage_auc_safe(df,global_dist_km)$mobility_auc_leakage,error=function(e) NA)) }

cat("foundation built; metrics defined\n")

# ---------------- 4. CLUSTERING - STRATUM-WISE ----------------
# Clusters are formed WITHIN each latitude-band stratum (county code 1 / 3).
# minclust = (n_treat * n_strata) * 2 = (2*2)*2 = 8 total; per-stratum m clusters must be >=4 and EVEN
# (so each stratum admits a balanced m/2 Treatment split). For n=57: maxclust=16 -> total K in {8,12,16},
# i.e. per-stratum m in {4,6,8}. Singleton-free (no cluster of size 1) per the singleton-rejection heuristic.
feat <- scale(as.matrix(gd[,c("village_long","village_lat")]))
# NOTE (audit item D1, resolved by disclosure 2026-09-06): this standardizes the coordinates
# before partitioning. Eq. (1) of the manuscript is written in these standardized coordinates,
# and the Study Data section (Sec. 2) and the clustering subsection (Sec. 3.1) disclose the
# resulting 1.33x weighting of latitude over longitude. The rescaling affects candidate
# generation only: every metric is evaluated on haversine, UTM-projected or kilometer
# coordinates, so none inherits it. The scale() call is unchanged because removing it would
# change the featured partition (ARI 0.86 against the raw-degree Spectral K=8 partition) and
# require a full re-run. See Supplement S3.2.
strat1 <- which(gd$county==1L); strat3 <- which(gd$county==3L)
spectral_cluster <- function(X,k){ D<-as.matrix(dist(X)); sig<-median(D[D>0]); W<-exp(-D^2/(2*sig^2)); diag(W)<-0
  deg<-rowSums(W); Dm<-diag(1/sqrt(deg+1e-9)); Ln<-diag(nrow(W))-Dm%*%W%*%Dm
  ev<-eigen(Ln,symmetric=TRUE); U<-ev$vectors[,order(ev$values)[1:k],drop=FALSE]; U<-U/sqrt(rowSums(U^2)+1e-9)
  kmeans(U,k,nstart=10,iter.max=50)$cluster }
cluster_one <- function(idx,m,method,jit=0){ X<-feat[idx,,drop=FALSE]; if(jit>0) X<-X+matrix(rnorm(length(X),0,jit),nrow(X))
  if(method=="Ward") cutree(hclust(dist(X),"ward.D2"),m)
  else if(method=="AvgLink") cutree(hclust(dist(X),"average"),m)
  else if(method=="CLARA") pam(X,m)$clustering
  else if(method=="Kmeans") kmeans(X,m,nstart=10,iter.max=50)$cluster
  else tryCatch(spectral_cluster(X,m),error=function(e) kmeans(X,m,nstart=5)$cluster) }
M_PER <- c(4,6,8)                                                 # clusters per stratum (>=4, even) -> total K {8,12,16}
clusterings <- list()
for(method in c("Ward","AvgLink","CLARA","Kmeans","Spectral")) for(m in M_PER){
  cfg <- NULL
  for(att in 1:80){                                              # singleton-avoidance: stochastic seeds + small coord jitter (att>1)
    jit <- if(att==1) 0 else 0.03
    c1<-cluster_one(strat1,m,method,jit); c3<-cluster_one(strat3,m,method,jit)
    if(length(unique(c1))==m && length(unique(c3))==m && min(table(c1))>=2 && min(table(c3))>=2){
      cl<-integer(n); cl[strat1]<-c1; cl[strat3]<-c3+m
      cfg<-list(method=method,k=2L*m,m=m,cl=cl,s1=1:m,s3=(m+1):(2*m)); break }
  }
  if(!is.null(cfg)) clusterings[[length(clusterings)+1]] <- cfg
}
cat(sprintf("valid configs: %d (method x total-K{8,12,16}; stratum-wise, singleton-free, balanced-splittable)\n", length(clusterings)))
rand_split <- function(cfg) c(sample(cfg$s1, cfg$m/2), sample(cfg$s3, cfg$m/2))   # balanced m/2-Treatment per stratum
enum_splits <- function(cfg, nmax=50){ C1<-combn(cfg$s1,cfg$m/2); C3<-combn(cfg$s3,cfg$m/2)
  g<-expand.grid(i=1:ncol(C1),j=1:ncol(C3)); if(nrow(g)>nmax) g<-g[sample(nrow(g),nmax),,drop=FALSE]
  lapply(1:nrow(g),function(r) c(C1[,g$i[r]],C3[,g$j[r]])) }
build_df <- function(cl, treat){ df<-gd; df$cluster_assignment<-cl; df$arm<-ifelse(cl%in%treat,"Treatment","Control"); df }
METRICS <- c("balance","wasser","euler","persistence_gap","vfe","density_symmetry","contam_auc","spatial_mixing","frontier_auc_exposure","mobility_auc_leakage")

# ---------------- 5. NAIVE NULL -> mu/sigma ----------------
# 1,000 per the run record; 800 was the untouched default.
NNULL <- as.integer(Sys.getenv("NNULL","1000")); cat(sprintf("Generating %d naive-baseline schemes...\n", NNULL))
null_mat <- matrix(NA_real_, NNULL, 10, dimnames=list(NULL,METRICS))
for(s in 1:NNULL){ cfg<-clusterings[[sample(length(clusterings),1)]]; tr<-rand_split(cfg)
  df<-build_df(cfg$cl,tr); if(length(unique(df$arm))<2) next; null_mat[s,]<-suppressWarnings(score_design(df)) }
null_mat <- null_mat[stats::complete.cases(null_mat[,c("balance","contam_auc","mobility_auc_leakage")]),,drop=FALSE]
naive_means <- colMeans(null_mat,na.rm=TRUE); naive_sds <- apply(null_mat,2,sd,na.rm=TRUE); naive_sds[naive_sds==0|is.na(naive_sds)]<-1
cat(sprintf("null pool: %d valid schemes\n", nrow(null_mat)))

# ---------------- 6. MAIN SCORING LOOP ----------------
NSPLIT <- as.integer(Sys.getenv("NSPLIT","50"))   # 50, not 35: the deposited 331-candidate matrix has
# configurations with 49 and 50 rows, which a cap of 35 cannot produce. 05_design_selection_MAP_results.md
# records the run as "<= 50 balanced splits sampled per config".
rows <- list()
for(cfg in clusterings){ sp<-enum_splits(cfg, NSPLIT); if(is.null(sp)) next
  for(tr in sp){ df<-build_df(cfg$cl,tr); if(length(unique(df$arm))<2) next
    mt<-suppressWarnings(score_design(df))
    rows[[length(rows)+1]] <- data.frame(method=cfg$method,k_value=cfg$k,as.list(mt),
      scheme_sig=paste(sort(df$village_code[df$arm=="Treatment"]),collapse="_"),stringsAsFactors=FALSE) } }
results_full <- do.call(rbind, rows); results_full <- results_full[stats::complete.cases(results_full[,METRICS]),,drop=FALSE]
cat(sprintf("scored designs: %d\n", nrow(results_full)))

# ---------------- 7. ORIENTED Z (d_), ENSEMBLE METRIC WEIGHTS, COMPOSITE ----------------
orient <- c(balance=-1,wasser=-1,euler=-1,persistence_gap=-1,vfe=-1,density_symmetry=+1,contam_auc=-1,spatial_mixing=-1,frontier_auc_exposure=-1,mobility_auc_leakage=-1)
dmat <- sapply(METRICS, function(m) orient[m]*(results_full[[m]]-naive_means[m])/naive_sds[m])
colnames(dmat) <- paste0("d_",METRICS); results_full <- cbind(results_full, as.data.frame(dmat)); d_cols <- paste0("d_",METRICS)
wmet <- ensemble_weights(as.matrix(results_full[,d_cols])); names(wmet)<-d_cols
results_full$composite_score <- as.numeric(as.matrix(results_full[,d_cols]) %*% wmet)

# ---------------- 8. DEDUP, OPTIMALITY, WINNER ----------------
results_dedup <- results_full %>% group_by(scheme_sig) %>% slice_max(composite_score,n=1,with_ties=FALSE) %>% ungroup() %>% select(-scheme_sig)
mn<-min(results_dedup$composite_score); mx<-max(results_dedup$composite_score)
results_dedup$optimality_index <- 100*(results_dedup$composite_score-mn)/(mx-mn+1e-9)
final_pool <- results_dedup %>% arrange(desc(composite_score)) %>% slice_head(n=40)
global_winner <- final_pool %>% slice_head(n=1)   # pool LEADER (argmax composite) as the featured selected design
cat(sprintf("\nSELECTED (pool leader): %s (k=%d) | Optimality %.2f/100 | composite %.3f\n", global_winner$method, global_winner$k_value, global_winner$optimality_index, global_winner$composite_score))
cat("elite-pool method x K composition:\n"); print(table(final_pool$method, final_pool$k_value))
write.csv(results_dedup[,c("method","k_value",d_cols,"composite_score","optimality_index")], file.path(BASE, "PROPOSED_design_selection_MAP.csv"), row.names=FALSE)

# ---------------- 9. FIGURES ----------------
metric_labels <- c(d_balance="Population Balance",d_wasser="Wasserstein Distance",d_density_symmetry="Density Symmetry",d_euler="Euler Characteristic",d_persistence_gap="Persistence Gap",d_spatial_mixing="Spatial Mixing",d_vfe="Variational Free Energy",d_contam_auc="Contamination AUC",d_frontier_auc_exposure="Frontier Risk",d_mobility_auc_leakage="Mobility Network Leakage")
p1 <- ggplot(results_full, aes(x=interaction(method,k_value,sep=" K = ",lex.order=TRUE), y=composite_score, fill=method)) +
  geom_boxplot(alpha=0.7,outlier.shape=NA) + geom_jitter(width=0.1,alpha=0.22,size=0.4) +
  geom_hline(yintercept=0,linetype="dashed",color="red",linewidth=1) + scale_fill_brewer(palette="Set2",name="Method") +
  labs(title="Composite Score Distribution by Method and K (public MAP geography)", subtitle="Dashed line = random-allocation baseline; higher score = higher composite rank", x="Method and K", y="Composite score") +
  theme_minimal(base_size=15) + theme(axis.text.x=element_text(angle=45,hjust=1,size=11), legend.position="bottom")
ggsave(file.path(FIGS,"composite_boxplot_MAP.png"), p1, width=11, height=6, dpi=150)
hm <- results_full %>% group_by(method,k_value) %>% summarise(across(all_of(d_cols), ~mean(.x,na.rm=TRUE)),.groups="drop") %>%
  pivot_longer(all_of(d_cols),names_to="Metric",values_to="Avg_Z") %>% mutate(Metric=factor(Metric,levels=names(metric_labels)))
# 2026-09-07 render check: one canonical configuration label, ordered by method then increasing K,
# so the heatmap rows read the same way as Table 4 and the optimization profile.
hm$Config <- factor(paste0(hm$method, " K = ", hm$k_value),
  levels=rev(unique(paste0(hm$method[order(hm$method, hm$k_value)], " K = ", hm$k_value[order(hm$method, hm$k_value)]))))
p2 <- ggplot(hm, aes(x=Metric, y=Config, fill=Avg_Z)) + geom_tile(color="white",linewidth=0.2) +
  scale_fill_gradient2(low="#2c7bb6",mid="#ffffbf",high="#d7191c",midpoint=0,
    breaks=scales::pretty_breaks(n=6)) + scale_x_discrete(labels=metric_labels) +
  theme_minimal(base_size=15) + labs(title="Metric Trade-offs by Method & Configuration (public MAP)", subtitle="Cooler = worse than the random-allocation baseline; warmer = better", x="Standardized Dimension", y="Configuration", fill="Avg Z") +
  theme(axis.text.x=element_text(angle=45,hjust=1,face="bold",size=11), axis.text.y=element_text(size=11), panel.grid=element_blank())
ggsave(file.path(FIGS,"metric_tradeoffs_heatmap_MAP.png"), p2, width=10, height=8, dpi=150)
zb <- data.frame(Metric=metric_labels[d_cols], Z=as.numeric(global_winner[,d_cols]))
p3 <- ggplot(zb, aes(x=reorder(Metric,Z), y=Z, fill=Z>0)) + geom_col(color="black",width=0.7) +
  geom_text(aes(label=sprintf("%.2f", Z)), hjust=-0.18, size=3.4) + coord_flip() + geom_hline(yintercept=0,linewidth=0.6) +
  scale_y_continuous(breaks=seq(0,1.5,0.5), limits=c(0,1.6), expand=expansion(mult=c(0,0.02))) +
  scale_fill_manual(values=c("FALSE"="#2c7bb6","TRUE"="#d7191c"),guide="none") +
  labs(title=sprintf("Optimization Profile: %s (K = %d), public MAP",global_winner$method,global_winner$k_value), subtitle="Z-scores against the stratified random-allocation baseline", x=NULL, y="Standardized Effect Size (Z)") + theme_minimal(base_size=14)
ggsave(file.path(FIGS,"optimization_profile_MAP.png"), p3, width=9, height=6, dpi=150)
rd <- as.data.frame(t(as.numeric(global_winner[,d_cols]))); colnames(rd)<-metric_labels[d_cols]
# 2026-09-05 (harness #22): radial axis is anchored at Z=0 (the naive-random baseline) and scaled by a
# fixed maximum, so the ring the caption calls "no better than random" really is Z=0. The previous
# min-max rescale put the selected design's own smallest Z at the centre, which was not Z=0.
ZMAX <- 2; rd_sc <- rd/ZMAX; rd_sc[rd_sc < 0] <- 0; rd_sc[rd_sc > 1] <- 1
rng <- c(0, ZMAX); rd_sc <- bind_cols(Group=paste0(global_winner$method," K = ",global_winner$k_value), rd_sc)
colnames(rd_sc) <- str_wrap(colnames(rd_sc),12)
pr_ <- tryCatch(ggradar(rd_sc, font.radar="sans", grid.min=0,grid.mid=0.5,grid.max=1, values.radar=c("","1.0","2.0"),
  group.colours="#1b9e77", background.circle.colour="#f0f0f0", plot.title="Standardized-gain radar: selected design (public MAP)"), error=function(e){cat("radar err:",conditionMessage(e),"\n");NULL})
if(!is.null(pr_)) ggsave(file.path(FIGS,"significance_radar_MAP.png"), pr_, width=10, height=9, dpi=150)

cat("\nwrote figures + PROPOSED_design_selection_MAP.csv\n")
for(f in c("composite_boxplot_MAP","significance_radar_MAP","optimization_profile_MAP","metric_tradeoffs_heatmap_MAP")) cat(sprintf("  %s.png exists: %s\n", f, file.exists(file.path(FIGS,paste0(f,".png")))))
cat("\n=== PER-METRIC Z (selected design) ===\n"); print(round(setNames(as.numeric(global_winner[,d_cols]),METRICS),3))
cat("=== ensemble metric weights ===\n"); print(round(setNames(wmet,METRICS),3))
saveRDS(results_full, file.path(CACHE, "ds_results.rds"))
