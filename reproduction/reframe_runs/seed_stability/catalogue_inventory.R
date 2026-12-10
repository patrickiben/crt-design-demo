#!/usr/bin/env Rscript
source("inputs.R")
V <- "summary"; dir.create(V,showWarnings=FALSE)
partition <- list();metric <- list();availability <- list();splits <- list()
for(i in 0:8){
    I <- get_inputs(i);C <- I$C
    ix <- if(i) readRDS(sprintf("catalogues/seed_%02d.rds",i)) else NULL
    if(i){
        metric[[i]] <- data.frame(draw=i,metric=names(ix$means),null_mean=ix$means,null_sd=ix$sds,
                                  metric_weight=unname(ix$metric_weights))
        stopifnot(all.equal(unname(ix$metric_weights),unname(C$wmet),tolerance=1e-12))
    }
    X <- C$rf_full
    mm <- grep("^d_",names(X),value=TRUE)
    for(p in unique(C$part)){
        id<-which(C$part==p); k<-C$rf$k_value[id[1]]
        partition[[length(partition)+1]] <- data.frame(draw=i,partition=p,k=k,unique_allocations=length(id),
          fully_scored=sum(paste(X$method,X$k_value)==p),FULL=sum(id%in%C$pools$FULL),
          winner=which.max(C$rf$composite_score)%in%id)
    }
    splits[[i+1]] <- data.frame(draw=i,design_seed=if(i)620000+i else 20260614,site_seed=if(i)610000+i else 20260610,
                scoring_pool_seed=if(i)630000+i else 20260612,valid_partitions=length(unique(C$part)),scored=nrow(X),
                distinct=nrow(C$rf),FULL_K8=sum(C$rf$k_value[C$pools$FULL]==8L),
                FULL_K12=sum(C$rf$k_value[C$pools$FULL]==12L),FULL_K16=sum(C$rf$k_value[C$pools$FULL]==16L),
                weight_check=max(abs(unname(as.matrix(X[,mm])%*%C$wmet)-X$composite_score)))
    for(nm in names(C$pools)) availability[[length(availability)+1]] <- data.frame(draw=i,design=nm,size=length(C$pools[[nm]]))
}
put <- function(x,name)write.csv(do.call(rbind,x),file.path(V,paste0(name,".csv")),row.names=FALSE)
put(partition,"partition_inventory");put(metric,"fresh_null_and_weights");put(splits,"catalogue_inventory");put(availability,"pool_availability")
