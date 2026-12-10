# Recover empirical per-cell uncertainty while retaining the numerical output of the legacy producers.
args<-commandArgs(TRUE);stopifnot(length(args)==2)
job<-args[1];root<-normalizePath(Sys.getenv("PKG","."));out<-normalizePath(args[2],mustWork=FALSE)
dir.create(out,recursive=TRUE,showWarnings=FALSE);setwd(root)
original<-sub("_c0$","",job);program<-file.path("supporting",paste0("PROPOSED_",original,".R"))
dest<-tempfile(); dir.create(dest); on.exit(unlink(dest,recursive=TRUE))
Sys.setenv(CCR_CACHE=file.path(root,"cache"),CCR_OUT=dest,CCR_CHOLERA_CSV=file.path(root,"supporting/data/yemen_cholera_governorate.csv"),
           CCR_COVID_CSV=file.path(root,"supporting/data/covid_louisiana_parishes.csv"),CSTR=if(endsWith(job,"_c0")) "0" else "0.35")
e<-new.env(parent=globalenv()); saved<-list(); alters<-0L
# The top-level source environment carries loop keys for the allocation, kernel and seed sweeps.
key<-function(names,frames,default=NA) {
  for(f in frames) for(k in names) if(exists(k,f,inherits=FALSE)) {
    v<-get(k,f,inherits=FALSE); if(is.atomic(v) && length(v)==1L && !is.na(v)) return(v)
  }
  default
}
e$record_loss<-function(original_value,M,target) {
  stopifnot(ncol(M)==4L,all(complete.cases(M)))
  er<-M[,1]-target;n<-length(er);rr<-sqrt(mean(er^2));stopifnot(isTRUE(all.equal(rr,original_value,tolerance=1e-14)))
  ok<-sum(M[,2]<=target & target<=M[,3]);rej<-sum(M[,4]<0.05)
  frames<-c(rev(sys.frames()),list(e))
  phase<-if(original=="sensitivity_MAP") {if(exists("B_tab",e,inherits=FALSE)) "pool size" else if(exists("A_tab",e,inherits=FALSE)) "censoring" else "kernel"} else "simulation"
  des<-if(phase=="pool size") "CRR" else key(if(original=="objectives_oc_MAP") "pn" else "dn",frames)
  analysis<-key(c("est_name","en","est"),frames)
  if(phase=="censoring") analysis<-"corezone"
  saved[[length(saved)+1L]]<<-data.frame(source_program=program,run=job,call_index=length(saved)+1L,
    phase=phase,design=des,analysis=analysis,delta=target,c=as.numeric(key(c("cstrength","cstr","CSTR"),frames)),
    kernel=if(phase=="kernel") key("kn",frames) else NA,
    kept_fraction=if(phase=="censoring") key("keepq",frames) else NA,
    pool_size=if(phase=="pool size") key("m",frames) else NA,
    candidate_seed=if(original=="pool_seed_stability_MAP") key("sd",frames) else NA,
    attempted=key(c("nrep","NREP"),frames),successful=n,covered=ok,rejected=rej,bias=mean(er),rmse=rr,
    coverage=ok/n,rejection=rej/n,mcse_bias=sd(er)/sqrt(n),mcse_rmse=sd(er^2)/(2*rr*sqrt(n)),
    mcse_coverage=sqrt(ok/n*(1-ok/n)/n),mcse_rejection=sqrt(rej/n*(1-rej/n)/n),
    mean_error_cubed=mean(er^3),mean_error_fourth=mean(er^4))
  original_value
}
# Only intercept the named RMSE calculation; all simulation and estimation code and RNG remain in place.
instrument<-function(x) {
  if(!is.call(x)) return(x)
  for(i in seq_along(x)[-1L]) {
    if(identical(x,quote(expr=))) next
    # Skip missing indices such as M[,1] without forcing missing arguments.
    if(identical(x[[i]],quote(expr=)) || is.null(x[[i]])) next
    n<-names(x)
    if(!is.null(n) && identical(n[i],"rmse") && is.call(x[[i]]) && identical(x[[i]][[1]],quote(sqrt))) {
      vars<-setdiff(all.vars(x[[i]]),"M");stopifnot(length(vars)==1L,vars %in% c("delta","delta_true"))
      x[[i]]<-substitute(record_loss(OLD,M,TARGET),list(OLD=x[[i]],TARGET=as.name(vars)))
      alters<<-alters+1L
    } else x[[i]]<-instrument(x[[i]])
  }
  x
}
for(x in parse(program)) eval(instrument(x),e)
stopifnot(alters==1L,length(saved)>0)
files<-list.files(dest,pattern="[.]csv$",full.names=TRUE)
if(endsWith(job,"_c0")) files<-files[endsWith(files,"_oc.csv")]
reference<-file.path("supporting",if(endsWith(job,"_c0")) sub("_oc.csv$","_oc_c0.csv",basename(files)) else basename(files))
stopifnot(length(files)>0,all(file.exists(reference)),all(unname(tools::md5sum(files))==unname(tools::md5sum(reference))))
rows<-do.call(rbind,saved)
stopifnot(all(rows$successful<=rows$attempted),all(rows$successful>1),all(is.finite(rows$mcse_rmse)),!anyNA(rows$analysis),!anyNA(rows$design))
write.csv(rows,file.path(out,paste0(job,".csv")),row.names=FALSE)
cat("Observed",nrow(rows),"fit cells and reproduced",length(files),"original files.\n")
