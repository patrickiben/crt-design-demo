args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Usage: Rscript --vanilla compute.R PACKAGE_ROOT EXISTING_OUTPUT_DIRECTORY")
script_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
stopifnot(length(script_arg)==1L)
source_dir <- dirname(normalizePath(gsub("~+~"," ",sub("^--file=","",script_arg),fixed=TRUE)))
source(file.path(source_dir,'bootstrap.R'))
suppressPackageStartupMessages(library(Rcpp))
sourceCpp(file.path(source_dir,'floor.cpp'))
# Build the independent paired profiles on the original producer's exact random draws.
make_mult <- function(d) {
  uc<-unique(d$cluster_assignment)
  replicate(6,tabulate(match(sample(uc,replace=TRUE),uc),nbins=length(uc))[match(d$cluster_assignment,uc)])
}
# Check native score consumes precisely the three cluster bootstrap batches in order.
saved_state <- .Random.seed
score_native <- score_design
invisible(score_native(df)); native_next <- .Random.seed
.Random.seed <- saved_state; for(i in 1:3) invisible(make_mult(df))
stopifnot(identical(native_next,.Random.seed))
.Random.seed <- saved_state
counter<-0L; captured<-vector('list',1344);flux<-array(0,c(n,n,5))
m<-gd$hhDensity*gd$mrate_5/100
for(k in 1:5) {
  dk<-global_dist_km;diag(dk)<-Inf
  flux[,,k]<-outer(m,m)/dk^(0.5+0.5*k)
}
den_flux<-rep(Inf,5);used_mob<-integer(5); hits_mob<-integer(5)
den_frontier<-Inf;hits_frontier<-0;used_frontier<-0
floor_hits<-matrix(0,2,20); site_counts<-floor_hits
score_design <- function(df) {
 counter<<-counter+1L;stopifnot(counter<=1344)
 tr<-df$arm=='Treatment';br<-make_mult(df);bf<-make_mult(df);bm<-make_mult(df)
 type<-if(counter<=1000)1 else 2
 vals<-lapply(seq_len(6),function(j)risk_pair(global_dist_km,br[,j],tr,df$mrate_5))
 vals<-Filter(function(v)v$valid,vals)
 if(length(vals)) {
  rr<-sapply(c('hist','bare'),function(nm)Reduce('+',lapply(vals,'[[',nm))/length(vals))
  auc<-colSums((rr[-1,,drop=FALSE]+rr[-20,,drop=FALSE])*.25)
  ratio<-rr[20,]/pmax(rr[4,],1e-6)
  floor_hits[type,]<<-floor_hits[type,]+Reduce('+',lapply(vals,'[[','hits'))
  site_counts[type,]<<-site_counts[type,]+Reduce('+',lapply(vals,'[[','count'))
 }else {auc<-c(0,0);ratio<-c(1,1)}
 dfr<-drop(crossprod(m,bf));den_frontier<<-min(den_frontier,dfr)
 hits_frontier<<-hits_frontier+sum(dfr<1e-6);used_frontier<<-used_frontier+6
 ok<-(colSums(bm[tr,,drop=FALSE])>0)&(colSums(bm[!tr,,drop=FALSE])>0)
 for(k in 1:5) if(any(ok)) {
  counts <- bm[,ok,drop=FALSE]
  ds <- colSums(counts*(flux[,,k]%*%counts))
  den_flux[k]<<-min(den_flux[k],ds);used_mob[k]<<-used_mob[k]+length(ds)
  hits_mob[k]<<-hits_mob[k]+sum(ds<1e-6)
 }
 captured[[counter]]<<-c(hist_auc=auc[[1]],bare_auc=auc[[2]],hist_mix=ratio[[1]],bare_mix=ratio[[2]])
 r<-setNames(rep(0,10),METRICS); r['contam_auc']<-auc[[1]];r['spatial_mixing']<-ratio[[1]];r
}
text<-source_text
begin<-grep('^NNULL <-',text);end<-grep('^results_full <- do.call',text)
stopifnot(length(begin)==1,length(end)==1)
eval(parse(text=text[begin:end]),envir=globalenv())
stopifnot(counter==1344,nrow(null_mat)==1000,nrow(results_full)==344,
    identical(results_full$scheme_sig,panel$scheme_sig),
    identical(results_full$k_value,panel$k_value),identical(results_full$method,panel$method))
a<-as.data.frame(do.call(rbind,captured));reference<-a[1:1000,]; scored<-a[1001:1344,]
diff_auc<-max(abs(scored$hist_auc-panel$contam_auc));diff_mix<-max(abs(scored$hist_mix-panel$spatial_mixing))
stopifnot(diff_auc<1e-9,max(abs(scored$hist_mix-panel$spatial_mixing)/pmax(1,abs(panel$spatial_mixing)))<1e-8)
standardize<-function(v,r) -(v-mean(r))/sd(r)
z<-as.matrix(panel[,paste0('d_',METRICS)])
old_auc<-standardize(scored$hist_auc,reference$hist_auc)
old_mix<-standardize(scored$hist_mix,reference$hist_mix)
stopifnot(max(abs(old_auc-z[,'d_contam_auc']))<1e-8,max(abs(old_mix-z[,'d_spatial_mixing']))<1e-8)
weights <- ensemble_weights(z);score<-drop(z%*%weights)
stopifnot(max(abs(score-panel$composite_score))<1e-10)
selected<-function(x) {ix<-order(-x);ix[!duplicated(panel$scheme_sig[ix])]}
ix<-selected(score);stopifnot(length(ix)==331,identical(ix,selected(panel$composite_score)))
baseix<-head(ix,40)
z[,c('d_contam_auc','d_spatial_mixing')]<-cbind(standardize(scored$bare_auc,reference$bare_auc),
                                                    standardize(scored$bare_mix,reference$bare_mix))
altweights<-ensemble_weights(z);alt<-drop(z%*%altweights); aix<-selected(alt);altix<-head(aix,40)
ans<-list(qualifying_rows=nrow(scored),nulls=nrow(reference),max_abs_auc_difference=diff_auc,
  max_abs_mix_difference=diff_mix,
  max_rel_mix_difference=max(abs(scored$hist_mix-panel$spatial_mixing)/pmax(1,abs(panel$spatial_mixing))),
  top40_overlap=length(intersect(panel$scheme_sig[baseix],panel$scheme_sig[altix])),
  original_winner_rank_after=match(panel$scheme_sig[ix[1]],panel$scheme_sig[aix]),
  alternative_winner_original_rank=match(panel$scheme_sig[aix[1]],panel$scheme_sig[ix]),
  nominated_record=ix[1],nominated_values=as.list(scored[ix[1],]),original_weights=weights,alternative_weights=altweights,
  source_null_mix=c(mean(reference$hist_mix),sd(reference$hist_mix)),alternative_null_mix=c(mean(reference$bare_mix),sd(reference$bare_mix)),
 frontier_den_min=den_frontier,frontier_bound_hits=hits_frontier,frontier_draws=used_frontier,
 mobility_den_min_by_exponent=den_flux,mobility_bound_hits_by_exponent=hits_mob,mobility_draws_by_exponent=used_mob,
 original_mix=as.list(table(panel$k_value[baseix])),alternative_mix=as.list(table(panel$k_value[altix])),
 signed_unchanged_source='supporting/PROPOSED_design_selection_MAP.R')
jsonlite::write_json(ans,file.path(O,'original_floor.json'),auto_unbox=TRUE,pretty=TRUE,digits=15)
write.csv(data.frame(kind=rep(c('null','candidate'),each=20),lambda_km=rep(seq(.5,10,.5),2),
                     bound=as.vector(t(floor_hits)),denominators=as.vector(t(site_counts))),
          file.path(O,'actual_floor_hits.csv'),row.names=FALSE)
write.csv(data.frame(panel=c(rep('null',1000),rep('candidate',344)),a),file.path(O,'paired_actual_profiles.csv'),row.names=FALSE)

pool_membership <- function(idx,label,values) {
  data.frame(pool=label,rank=seq_along(idx),candidate=idx,method=panel$method[idx],
             K=panel$k_value[idx],treated_site_signature=panel$scheme_sig[idx],
             composite=values[idx],stringsAsFactors=FALSE)
}
membership <- rbind(pool_membership(baseix,'deposited',score),
                    pool_membership(altix,'no_weight_sum_floor',alt))
stopifnot(nrow(membership)==80,all(table(membership$pool)==40))
write.csv(membership,file.path(O,'pool_membership.csv'),row.names=FALSE)
