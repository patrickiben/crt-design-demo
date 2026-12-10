#!/usr/bin/env Rscript
# ============================================================================
# Public-data edition. Two console-only quantities given deposited artifacts (harness G15 amendment
# 2026-09-06: a number quoted from console output has no artifact). Added 2026-09-06.
#   (1) LEAVE-ONE-OUT ABLATION of the composite RANKING: drop one metric's weighted term (weights NOT
#       recomputed, exactly as the manuscript states), re-rank the 331 deduplicated candidates, and
#       report the Spearman correlation with the full ranking, the mean absolute rank displacement,
#       and the rank of the featured design under each reduced objective.
#   (2) The SELECTED DESIGN'S PROFILE: raw metric value, null mean and SD (recovered exactly from the
#       affine map Z = orient*(raw - mu)/sigma over the 331 rows), Z, plus arm-level counts, examined
#       totals, baseline prevalence means, cross-arm gravity flux and realized exposure.
#   (3) EQUAL-WEIGHT CHECK: rank of the featured design and elite-pool overlap when the ten metrics
#       are equally weighted instead of ensemble-weighted (external review, Priority-2 item 1.4).
# Weights are recomputed by the same ensemble_weights() the design engine uses, on results_full as
# the engine does (line 247), so they match the deposited composite. Base R only.
# ============================================================================
set.seed(20260614)
BASE <- Sys.getenv("CCR_OUT", "."); CACHE <- Sys.getenv("CCR_CACHE", "cache"); dir.create(BASE, showWarnings=FALSE, recursive=TRUE)
gd <- readRDS(file.path(CACHE, "ds_foundation.rds"))$gd
rf_full <- readRDS(file.path(CACHE, "ds_results.rds"))
ensemble_weights <- function(Dm){ Dm<-Dm[stats::complete.cases(Dm),,drop=FALSE]; if(nrow(Dm)<3) return(rep(1/ncol(Dm),ncol(Dm)))
  Dn<-apply(Dm,2,function(x){r<-diff(range(x)); if(r==0) rep(0.5,length(x)) else (x-min(x))/r})
  sigma<-apply(Dn,2,sd); R<-suppressWarnings(cor(Dn)); R[is.na(R)]<-0
  critic<-sigma*apply(R,2,function(c) sum(1-c)); critic<-critic/sum(critic)
  p<-sweep(Dn,2,colSums(Dn)+1e-9,"/"); ent<- -apply(p*log(p+1e-12),2,sum)/log(nrow(Dn)); entw<-(1-ent)/sum(1-ent)
  B<-250; rv<-matrix(0,B,ncol(Dm)); for(b in 1:B){idx<-sample(nrow(Dn),replace=TRUE); rv[b,]<-apply(Dn[idx,,drop=FALSE],2,function(x) mean(rank(x)))}
  stab<-1/(apply(rv,2,var)+1e-6); stabw<-stab/sum(stab)
  wf<-exp((log(pmax(critic,1e-6))+log(pmax(entw,1e-6))+log(pmax(stabw,1e-6)))/3); wf/sum(wf) }
mets <- c("balance","wasser","euler","persistence_gap","vfe","density_symmetry","contam_auc","spatial_mixing","frontier_auc_exposure","mobility_auc_leakage")
d_cols <- paste0("d_", mets)
wmet <- ensemble_weights(as.matrix(rf_full[,d_cols])); names(wmet) <- d_cols
comp_full <- as.numeric(as.matrix(rf_full[,d_cols]) %*% wmet)
stopifnot(max(abs(comp_full - rf_full$composite_score)) < 1e-9)   # the recomputed composite must equal the deposited one
# deduplicate exactly as the engine does: keep the best-scoring representative per scheme_sig
o <- order(-comp_full); rf <- rf_full[o,][!duplicated(rf_full$scheme_sig[o]),]; comp <- as.numeric(as.matrix(rf[,d_cols]) %*% wmet)
M <- nrow(rf); cat(sprintf("deduplicated candidates: %d | featured: %s K=%d composite %.4f\n", M, rf$method[1], rf$k_value[1], comp[1]))
win <- which.max(comp); stopifnot(win==1)
full_rank <- rank(-comp)

## (1) leave-one-out
loo <- do.call(rbind, lapply(seq_along(d_cols), function(j){ keep <- d_cols[-j]
  red <- as.numeric(as.matrix(rf[,keep]) %*% wmet[keep]); rr <- rank(-red)
  data.frame(metric_dropped=mets[j], weight=round(wmet[j],4), spearman_rho=round(cor(full_rank, rr, method="spearman"),4),
    one_minus_rho=round(1-cor(full_rank, rr, method="spearman"),4), mean_abs_rank_shift=round(mean(abs(full_rank-rr)),2),
    mean_abs_rank_shift_normalized=round(mean(abs(full_rank-rr))/M,4), featured_rank_reduced=rr[win], row.names=NULL) }))
cat("\n-- leave-one-out ablation of the composite ranking --\n"); print(loo, row.names=FALSE)
cat(sprintf("mean rho %.4f | mean (1-rho) %.4f | mean normalized rank shift %.4f\n", mean(loo$spearman_rho), mean(loo$one_minus_rho), mean(loo$mean_abs_rank_shift_normalized)))
write.csv(loo, file.path(BASE, "PROPOSED_loo_ablation_MAP.csv"), row.names=FALSE)

## (3) equal weights
weq <- rep(1/10, 10); comp_eq <- as.numeric(as.matrix(rf[,d_cols]) %*% weq); r_eq <- rank(-comp_eq)
top_full <- order(-comp)[1:40]; top_eq <- order(-comp_eq)[1:40]
eqtab <- data.frame(featured_rank_equal_weights=r_eq[win], equal_weight_winner=paste(rf$method[which.max(comp_eq)], rf$k_value[which.max(comp_eq)]),
  elite_overlap_40=length(intersect(top_full, top_eq)), spearman_full_vs_equal=round(cor(full_rank, r_eq, method="spearman"),4),
  equal_pool_K8=sum(rf$k_value[top_eq]==8), equal_pool_K12=sum(rf$k_value[top_eq]==12), equal_pool_K16=sum(rf$k_value[top_eq]==16))
cat("\n-- equal-weight check --\n"); print(eqtab, row.names=FALSE)
write.csv(eqtab, file.path(BASE, "PROPOSED_equal_weights_check_MAP.csv"), row.names=FALSE)

## (2) selected-design profile
orient <- c(-1,-1,-1,-1,-1,+1,-1,-1,-1,-1); names(orient) <- mets      # only Density Symmetry is preferred large
prof <- do.call(rbind, lapply(seq_along(mets), function(j){ raw <- rf_full[[mets[j]]]; z <- rf_full[[d_cols[j]]]; ok <- is.finite(raw)&is.finite(z)
  fit <- lm(z[ok] ~ raw[ok]); slope <- coef(fit)[2]; icpt <- coef(fit)[1]; sigma <- orient[j]/slope; mu <- -icpt*sigma/orient[j]
  resid <- max(abs(residuals(fit)))
  data.frame(metric=mets[j], orientation=ifelse(orient[j]>0,"higher better","lower better"), weight=round(wmet[j],4),
    raw_value=signif(rf[[mets[j]]][win],5), null_mean=signif(mu,5), null_sd=signif(sigma,5), Z=round(rf[[d_cols[j]]][win],3),
    affine_fit_max_resid=signif(resid,3), row.names=NULL) }))
cat("\n-- selected design: per-metric profile --\n"); print(prof, row.names=FALSE)
write.csv(prof, file.path(BASE, "PROPOSED_selected_design_profile_MAP.csv"), row.names=FALSE)
# arm-level facts
n <- nrow(gd); tr <- as.integer(strsplit(rf$scheme_sig[win],"_")[[1]]); a <- as.integer(seq_len(n) %in% tr)
v <- data.frame(lon=gd$village_long, lat=gd$village_lat, dens=gd$hhDensity, p0=gd$mrate_5/100, strat=gd$county)
hav <- function(la1,lo1,la2,lo2){R<-6371;toR<-pi/180;dphi<-(la2-la1)*toR;dl<-(lo2-lo1)*toR;a<-sin(dphi/2)^2+cos(la1*toR)*cos(la2*toR)*sin(dl/2)^2;2*R*asin(pmin(1,sqrt(a)))}
D <- matrix(0,n,n); for(i in 1:n) for(j in 1:n) if(i!=j) D[i,j]<-hav(v$lat[i],v$lon[i],v$lat[j],v$lon[j]); Dfloor<-pmax(D,0.05); diag(Dfloor)<-Inf
G <- outer(v$dens,v$dens)/(Dfloor^2); diag(G)<-0; kappa<-0.5*rowSums(G); kappa[kappa<=0]<-1
cr <- G*outer(a,a,function(x,y) as.numeric(x!=y)); s <- 1-exp(-rowSums(cr)/kappa)
arm <- data.frame(arm=c("treatment","control"), sites=c(sum(a==1),sum(a==0)),
  sites_stratum_south=c(sum(a==1 & v$strat==min(v$strat)), sum(a==0 & v$strat==min(v$strat))),
  examined_total=c(sum(v$dens[a==1]),sum(v$dens[a==0])), mean_baseline_prevalence=round(c(mean(v$p0[a==1]),mean(v$p0[a==0])),4),
  examined_weighted_prevalence=round(c(weighted.mean(v$p0[a==1],v$dens[a==1]),weighted.mean(v$p0[a==0],v$dens[a==0])),4),
  mean_realized_exposure=round(c(mean(s[a==1]),mean(s[a==0])),3))
cat("\n-- selected design: arm-level facts --\n"); print(arm, row.names=FALSE)
cat(sprintf("cross-arm gravity flux 2 a'G(1-a) = %.4g | mean realized exposure %.3f | raw mobility leakage AUC %.5g\n", 2*sum(a*(G%*%(1-a))), mean(s), rf$mobility_auc_leakage[win]))
arm$cross_arm_gravity_flux <- 2*sum(a*(G%*%(1-a))); arm$raw_mobility_leakage_auc <- rf$mobility_auc_leakage[win]
# 2026-09-06b (harness G15): the inter-site distances quoted in the Results now have an artifact
Dn <- D; diag(Dn) <- Inf; nn <- apply(Dn, 1, min); allp <- D[upper.tri(D)]
arm$median_nearest_neighbour_km <- median(nn); arm$median_all_pairs_km <- median(allp)
cat(sprintf("median nearest-neighbour distance %.3f km | median all-pairs distance %.1f km\n", median(nn), median(allp)))
write.csv(arm, file.path(BASE, "PROPOSED_selected_design_arms_MAP.csv"), row.names=FALSE)
cat("\nwrote PROPOSED_loo_ablation_MAP.csv, PROPOSED_equal_weights_check_MAP.csv, PROPOSED_selected_design_profile_MAP.csv, PROPOSED_selected_design_arms_MAP.csv\n")
