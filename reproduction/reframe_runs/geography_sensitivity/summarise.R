#!/usr/bin/env Rscript
# Run from package root, after the direct simulation. Independent outcome seeds
# separate the two geographic experiments. Batches are paired within each.
root<-normalizePath(".");out<-Sys.getenv("GEO54_OUT",file.path(root,"reframe_runs/geography_sensitivity"))
reference<-file.path(root,"reframe_runs/crossover_check")
original<-readLines(file.path(reference,"summarise.R"))
a<-which(startsWith(original,"expected_batches <-"));end<-which(startsWith(original,"prefix <- "))
stopifnot(length(a)==1L,length(end)==1L)
summarize <- function(path,denom) {
  x<-read.csv(path)
  x<-x[x$denom==denom,]
  eval(parse(text=original[a:(end-1L)]),envir=environment())
  list(points=point,paired=means,brackets=bracket,batches=z,critical=tc_sim)
}
new<-summarize(file.path(out,"production54_batches.csv.gz"),"retained_examinations")
old<-summarize(file.path(reference,"production_batches.csv.gz"),"distinct_children")
stopifnot(nrow(new$points)==561L,nrow(new$paired)==918L,nrow(new$brackets)==54L)
write.csv(new$points,file.path(out,"design_performance.csv"),row.names=FALSE)
write.csv(new$paired,file.path(out,"paired_comparisons.csv"),row.names=FALSE)
write.csv(new$brackets,file.path(out,"crossing_brackets.csv"),row.names=FALSE)
# Delta-method precision for the adjacent-grid interpolant, conditional on the
# reported pair of adjacent grid points; the sign brackets allow ambiguous roots.
keys<-c("structure","design_site","design_cluster")
interpolants<-function(res) {
  y<-res$brackets
  ans<-lapply(seq_len(nrow(y)),function(i){
    row<-y[i,]
    if(row$raw_changes!=1)return(data.frame(row[keys],root=NA,mcse=NA))
    b<-res$batches
    for(k in keys)b<-b[b[[k]]==row[[k]],]
    st<-as.numeric(c(row$raw_left,row$raw_right))
    # Machine representations of .075, .150, ... need not equal parsed decimal literals.
    near<-function(s){r<-b[abs(b$strength-s)<1e-10,];r$diff[order(r$batch)]}
    left<-near(st[1]);right<-near(st[2]);B<-length(left)
    stopifnot(B==100L,length(right)==B)
    x<-mean(left);z<-mean(right);gap<-diff(st)
    estimate<-st[1]-gap*x/(z-x)
    stopifnot(abs(estimate-as.double(row$linear_descriptive_root))<1e-10)
    influence<-gap*(-z*left+x*right)/(z-x)^2
    data.frame(row[keys],root=estimate,mcse=sd(influence)/sqrt(B))
  })
  do.call(rbind,ans)
}
nr<-interpolants(new);orr<-interpolants(old)
cmp<-merge(nr,orr,by=keys,suffixes=c("_54","_57"))
cmp$shift<-cmp$root_54-cmp$root_57
cmp$mcse_shift<-sqrt(cmp$mcse_54^2+cmp$mcse_57^2)
cmp$pointwise_low<-cmp$shift-qt(.975,99)*cmp$mcse_shift
cmp$pointwise_high<-cmp$shift+qt(.975,99)*cmp$mcse_shift
write.csv(cmp,file.path(out,"crossing_geography_comparisons.csv"),row.names=FALSE)
br<-merge(new$brackets,cmp,by=keys)
summary<-do.call(rbind,lapply(split(br,interaction(br[c("structure","design_site")],drop=TRUE)),function(d){
  allok<-all(d$raw_changes==1);bracketed<-all(d$simultaneous_negative_to_positive_only)
  data.frame(structure=d$structure[1],site=d$design_site[1],pools=nrow(d),
    observed_single=sum(d$raw_changes==1),simultaneously_bracketed=sum(d$simultaneous_negative_to_positive_only),
    root_min=if(allok)min(d$root_54) else NA,root_max=if(allok)max(d$root_54) else NA,
    original_min=min(d$root_57),original_max=max(d$root_57),
    lowest_confirmed_grid=if(bracketed)min(as.numeric(d$simultaneous_left)) else NA,
    highest_confirmed_grid=if(bracketed)max(as.numeric(d$simultaneous_right)) else NA,
    max_bracket_width=if(bracketed)max(as.numeric(d$simultaneous_right)-as.numeric(d$simultaneous_left)) else NA,
    shift_min=if(allok)min(d$shift) else NA,shift_max=if(allok)max(d$shift) else NA)
}))
write.csv(summary,file.path(out,"crossing_ranges.csv"),row.names=FALSE)
cat("Bonferroni two-sided 95% Monte Carlo family",nrow(new$paired),"paired differences; t(99)",new$critical,"\n")
print(summary,row.names=FALSE)
keyed<-new$paired
# The original .35 value is represented on this grid as 14*.025. Pick by tolerance.
endpoints<-keyed[abs(keyed$strength)<1e-12|abs(keyed$strength-.35)<1e-12,]
write.csv(endpoints,file.path(out,"endpoint_design_differences.csv"),row.names=FALSE)
cat("c=0, all site minus cluster lower RMSE under simultaneous MC intervals:",all(endpoints$simultaneous_upper[abs(endpoints$strength)<1e-12]<0),
    "; c=.35, all higher:",all(endpoints$simultaneous_lower[abs(endpoints$strength-.35)<1e-12]>0),"\n")
# Paired within-batch comparison of the leakage-only pool with the other
# eight cluster pools at the primary nonzero strength; separate descriptive family.
xx<-read.csv(file.path(out,"production54_batches.csv.gz"))
bb<-subset(xx,abs(strength-.35)<1e-10 & !design%in%c("SR","CRR"))
refbias<-subset(bb,design=="CC-cluster",select=c("structure","batch","bias"))
other<-merge(subset(bb,design!="CC-cluster"),refbias,by=c("structure","batch"),suffixes=c("_other","_cc"))
cc<-do.call(rbind,lapply(split(other,interaction(other[c("structure","design")],drop=TRUE)),function(d) {
  di<-d$bias_other-d$bias_cc; B<-length(di);se<-sd(di)/sqrt(B);cval<-qt(1-.05/(2*24),B-1)
  data.frame(structure=d$structure[1],design=d$design[1],mean_other=mean(d$bias_other),mean_cc=mean(d$bias_cc),
     delta_other_minus_cc=mean(di),mcse=se,simultaneous_low=mean(di)-cval*se,simultaneous_high=mean(di)+cval*se)
}))
write.csv(cc,file.path(out,"cluster_bias_ordering.csv"),row.names=FALSE)
