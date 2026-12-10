#!/usr/bin/env Rscript
# Paired independent-batch Monte Carlo uncertainty. Run from crossover_check/, the folder above this one:
#   Rscript --vanilla with_balance_only/summarise_with_CR.R production
# Variant of crossover_check/summarise.R (Claude (Opus 5.5), 7 December 2026): three site designs (SR, CR, CRR)
# instead of two, so the simultaneous family has 2,754 contrasts instead of 1,836; it reads and writes in
# with_balance_only/, and its outputs carry the prefix with_CR_.
argv <- commandArgs(trailingOnly=TRUE)
mode <- if (length(argv)) match.arg(argv[1],c("benchmark","production")) else "production"
setwd("with_balance_only")
input <- paste0(mode,"_batches_with_CR.csv")
if (!file.exists(input) && file.exists(paste0(input,".gz"))) input <- paste0(input,".gz")
x <- read.csv(input)
expected_batches <- length(unique(x$batch))
stopifnot(!anyDuplicated(x[c("structure","denom","design","strength","batch")]),
          min(x$mse)>0, expected_batches>=2)
key <- c("structure","denom","design","strength")
by_key <- function(df, fields) split(df,interaction(df[fields],drop=TRUE))
some <- function(rows, cols) rows[1,cols,drop=FALSE]
point <- do.call(rbind,lapply(by_key(x,key),function(rows) {
    stopifnot(nrow(rows)==expected_batches)
    mse <- mean(rows$mse); rmse <- sqrt(mse); B <- nrow(rows)
    data.frame(some(rows,key),mse=mse,rmse=rmse,bias=mean(rows$bias),
               mcse_rmse=sd(rows$mse)/(2*rmse*sqrt(B)), mcse_bias=sd(rows$bias)/sqrt(B))
}))
join <- c("structure","denom","strength","batch")
site <- subset(x, design %in% c("SR","CR","CRR"),c(join,"design","mse"))
cluster <- subset(x, !design %in% c("SR","CR","CRR"),c(join,"design","mse"))
z <- merge(site,cluster,by=join,suffixes=c("_site","_cluster"))
z$diff <- z$mse_site-z$mse_cluster
key <- c("structure","denom","design_site","design_cluster","strength")
B <- expected_batches
ncomparisons <- nrow(unique(z[key]))
tc <- qt(.975,B-1); tc_sim <- qt(1-.05/(2*ncomparisons),B-1)
means <- do.call(rbind,lapply(by_key(z,key),function(y) {
    y <- y[order(y$batch),]; stopifnot(nrow(y)==B)
    delta <- mean(y$diff); se <- sd(y$diff)/sqrt(B)
    rs <- sqrt(mean(y$mse_site)); rc <- sqrt(mean(y$mse_cluster))
    err_rmse <- sd(y$mse_site/(2*rs)-y$mse_cluster/(2*rc))/sqrt(B)
    data.frame(some(y,key),rmse_site=rs,rmse_cluster=rc,rmse_diff=rs-rc,
               mcse_rmse_diff=err_rmse,mse_diff=delta,mcse_mse_diff=se,
               pointwise_lower=delta-tc*se,pointwise_upper=delta+tc*se,
               simultaneous_lower=delta-tc_sim*se,simultaneous_upper=delta+tc_sim*se)
}))
# Use measured signs only. Never assume a monotone trend or discard reversals.
groups <- c("structure","denom","design_site","design_cluster")
grid_roots <- function(y) {
    y <- y[order(y$strength),]
    d <- y$mse_diff; c <- y$strength
    result <- some(y,groups)
    raw <- sign(d)
    change <- which(diff(raw)!=0)
    encode <- function(x) paste(sprintf("%.3f",x),collapse="|")
    interpolate <- function(i) c[i]-d[i]*(c[i+1]-c[i])/(d[i+1]-d[i])
    result$raw_changes <- length(change)
    result$raw_sign_sequence <- paste(ifelse(raw>0,"+","-"),collapse="")
    result$raw_left <- encode(c[change]); result$raw_right <- encode(c[change+1])
    result$linear_descriptive_root <- paste(sprintf("%.15g",vapply(change,interpolate,0.0)),collapse="|")
    for (interval in c("pointwise","simultaneous")) {
        lo <- y[[paste0(interval,"_lower")]]; hi <- y[[paste0(interval,"_upper")]]
        s <- ifelse(lo>0,1L,ifelse(hi<0,-1L,0L))
        known <- which(s!=0L)
        k <- which(diff(s[known])!=0)
        result[[paste0(interval,"_sign_sequence")]] <- paste(c("-","?","+")[s+2L],collapse="")
        result[[paste0(interval,"_changes")]] <- length(k)
        result[[paste0(interval,"_left")]] <- encode(c[known[k]])
        result[[paste0(interval,"_right")]] <- encode(c[known[k+1L]])
        result[[paste0(interval,"_negative_to_positive_only")]] <-
            length(k)==1 && s[known[k]]<0 && s[known[k+1L]]>0
    }
    result$grid_min <- min(c);result$grid_max <- max(c);result$n_grid <- length(c);result
}
bracket <- do.call(rbind,lapply(by_key(means,groups),grid_roots))
order_rows <- function(x,keys) x[do.call(order,x[keys]),]
point <- order_rows(point,c("structure","denom","design","strength"))
means <- order_rows(means,key)
bracket <- order_rows(bracket,groups)
prefix <- if (mode=="benchmark") "benchmark_with_CR_" else "with_CR_"
put <- function(x,name) write.csv(x,paste0(prefix,name),row.names=FALSE,na="")
if (mode=="production") {
    put(point,"design_performance.csv");put(means,"paired_comparisons.csv")
    put(bracket,"crossing_brackets.csv")
}
cat(sprintf("%d batches per structure. %d comparisons in simultaneous family; pointwise t %.4f; Bonferroni t %.4f.\n",
            B,ncomparisons,tc,tc_sim))
print(table(bracket$raw_changes,bracket$simultaneous_changes))
if (mode=="production") {
    stopifnot(nrow(point)==1224,nrow(means)==2754,nrow(bracket)==162,
              all(is.finite(means$mcse_mse_diff)),all(means$mcse_mse_diff>0))
    if (all(bracket$raw_changes==1) && all(bracket$simultaneous_negative_to_positive_only)) {
        bracket$root <- as.numeric(bracket$linear_descriptive_root)
        bracket$left <- as.numeric(bracket$simultaneous_left)
        bracket$right <- as.numeric(bracket$simultaneous_right)
        compact <- do.call(rbind,lapply(by_key(bracket,c("structure","denom","design_site")),function(y)
          data.frame(some(y,c("structure","denom","design_site")),n_clusters=nrow(y),
                     min_linear_root=min(y$root),max_linear_root=max(y$root),
                     lowest_supported_endpoint=min(y$left), highest_supported_endpoint=max(y$right),
                     largest_bracket_width=max(y$right-y$left))))
        put(compact,"crossing_ranges.csv"); print(compact,row.names=FALSE,digits=4)
        d <- compact[compact$denom=="distinct_children",]
        labels <- c(independent="Independent",shared10="Shared at 10~km",shared50="Shared at 50~km")
        lines <- vapply(names(labels),function(nm) {
            get_range <- function(site) {
                row <- d[d$structure==nm & d$design_site==site,]
                stopifnot(nrow(row)==1)
                sprintf("%.3f--%.3f",row$min_linear_root,row$max_linear_root)
            }
            paste(labels[[nm]],"&",get_range("SR"),"&",get_range("CR"),"&",get_range("CRR"),strrep(intToUtf8(92),2))
        },"")
        writeLines(lines,"with_CR_crossover_ranges_table.tex")

    }
}
