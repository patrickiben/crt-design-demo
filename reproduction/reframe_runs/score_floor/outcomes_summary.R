# Rscript --vanilla reframe_runs/score_floor/outcomes_summary.R input_batches.csv[.gz] existing_output_folder
args <- commandArgs(trailingOnly=TRUE); stopifnot(length(args)==2L,dir.exists(args[2]))
d <- read.csv(args[1]); output <- args[2]
designs <- c('SR','CRR','deposited','alternative'); fields <- c('independent','shared10','shared50')
stopifnot(setequal(unique(d$design),designs),setequal(unique(d$field),fields),setequal(unique(d$c),c(0,.35)),
          !anyDuplicated(d[c('field','batch','c','design')]),all(is.finite(d$mse)),all(d$mse>0),all(is.finite(d$bias)))
pairs <- data.frame(first=c('alternative',rep('deposited',2),rep('alternative',2)),second=c('deposited','SR','CRR','SR','CRR'))
J <- length(unique(d$batch)); ncomp <- nrow(pairs)*length(fields)*2
stopifnot(J>=3,nrow(d)==J*24,ncomp==30)
t95 <- qt(.975,J-1); tfamily <- qt(1-.05/(2*ncomp),J-1)
perf <- list();comp <- list()
for(field in fields) for(str in c(0,.35)) {
  cell <- d[d$field==field & d$c==str,]
  per <- lapply(designs,function(des) {
    s <- cell[cell$design==des,];s <- s[order(s$batch),]
    stopifnot(identical(s$batch,seq_len(J)),!anyDuplicated(s$seed))
    s
  });names(per)<-designs
  for(des in designs) {
    s <- per[[des]];m <- mean(s$mse);r <- sqrt(m)
    perf[[length(perf)+1L]] <- data.frame(field=field,c=str,design=des,mse=m,rmse=r,mcse_rmse=sd(s$mse)/(2*r*sqrt(J)),
                                          bias=mean(s$bias),mcse_bias=sd(s$bias)/sqrt(J))
  }
  for(i in seq_len(nrow(pairs))) {
    s <- per[[pairs$first[i]]]; t <- per[[pairs$second[i]]]
    stopifnot(identical(s$seed,t$seed))
    rs <- sqrt(mean(s$mse));rt <- sqrt(mean(t$mse))
    x <- rs-rt;se <- sd(s$mse/(2*rs)-t$mse/(2*rt))/sqrt(J)
    dm <- s$mse-t$mse
    comp[[length(comp)+1L]] <- data.frame(field=field,c=str,first=pairs$first[i],second=pairs$second[i],rmse_diff=x,
              paired_mcse_rmse=se,pointwise_lower=x-t95*se,pointwise_upper=x+t95*se,
              family_lower=x-tfamily*se,family_upper=x+tfamily*se,mse_diff=mean(dm),paired_mcse_mse=sd(dm)/sqrt(J))
  }
}
write.csv(do.call(rbind,perf),file.path(output,'outcomes_performance.csv'),row.names=FALSE)
write.csv(do.call(rbind,comp),file.path(output,'outcomes_comparisons.csv'),row.names=FALSE)
