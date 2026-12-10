# The six finite-cluster estimators share trials, and four share point estimates.
args <- commandArgs(TRUE)
stopifnot(length(args)==2,as.integer(args[2])>0)
root <- normalizePath(Sys.getenv("PKG","."))
out <- normalizePath(args[1],mustWork=FALSE);dir.create(out,recursive=TRUE,showWarnings=FALSE);out<-normalizePath(out)
setwd(file.path(root,"reframe_runs"));Sys.setenv(PKG=root)
program <- "check3/neon_df_check.R"
ex <- parse(program);id <- which(vapply(ex,function(x)is.call(x) && identical(x[[1]],quote(`<-`)) && identical(x[[2]],quote(res)),logical(1)))
stopifnot(length(id)==1L);e<-new.env(parent=globalenv());for(i in seq_len(id-1L))eval(ex[[i]],e)
f<-e$cell;body0<-body(f);j<-length(body0);stopifnot(identical(body0[[j]][[1]],quote(do.call)))
body0[[j]]<-substitute(list(table=VALUE,M=M),list(VALUE=body0[[j]]));body(f)<-body0
ref<-read.csv("check3/neon_df_check.csv")
calc<-function(i) {
  g<-e$grid[i,]; seed<-660000+i; obj<-with(g,f(if(lab=="50km") e$C50 else e$Cs, lab,pn,delta,cc,e$NREP,seed))
  z<-obj$table;ids<-which(ref$structure==g$lab & ref$pool==g$pn & ref$delta==round(g$delta,4) & ref$c==g$cc)
  stopifnot(nrow(z)==length(ids),identical(names(z),names(ref)),isTRUE(all.equal(z,ref[ids,],check.attributes=FALSE)))
  do.call(rbind,lapply(seq_along(ids),function(k) {
    er<-obj$M[,2*k-1]-g$delta; rej<-obj$M[,2*k]<0.05; n<-length(er); loss<-er^2
    data.frame(source="reframe_runs/check3/neon_df_check.csv",row=ids[k],seed=seed,structure=g$lab,design=g$pn,
      c=g$cc,delta=g$delta,analysis=z$estimator[k],successful=n,bias=mean(er),rmse=sqrt(mean(loss)),
      rejection=mean(rej),mcse_bias=sd(er)/sqrt(n),mcse_rmse=sd(loss)/(2*sqrt(mean(loss)*n)),
      mcse_rejection=sqrt(mean(rej)*(1-mean(rej))/n))
  }))
}
results<-parallel::mclapply(seq_len(nrow(e$grid)),calc,mc.cores=as.integer(args[2]))
stopifnot(all(vapply(results,is.data.frame,logical(1))))
write.csv(do.call(rbind,results),file.path(out,"finite_cluster_uncertainty.csv"),row.names=FALSE)
