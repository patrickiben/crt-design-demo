#!/usr/bin/env Rscript
# Usage: Rscript --vanilla summarise_grid.R PATH/TO/PRODUCTION
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
out <- args[1]
z <- read.csv(file.path(out,"batches.csv.gz"), stringsAsFactors=FALSE)
pools <- read.csv(file.path(out,"pool_weights.csv"), stringsAsFactors=FALSE)$design
sites <- c("SR","CRR","local_search")
clusters <- setdiff(pools,sites)
structures <- c("independent","shared10","shared50")
grid <- c(seq(0,.6,by=.025), .7,.8,.9,1)
z$g <- match(round(z$strength,4), round(grid,4))
batches <- 100L
stopifnot(length(clusters)==9L, nrow(z)==length(structures)*length(pools)*length(grid)*batches,
          all(is.finite(z$mse)), all(is.finite(z$bias)), all(z$mse>0), !anyNA(z$g),
          all(table(z$structure,z$design,z$g)==batches),
          !anyDuplicated(z[c("structure","design","g","batch")]),
          all(z$seed == 7850000L + 1000L*match(z$structure,structures) + z$batch))
z <- z[order(z$structure,z$g,z$design,z$batch),]
bycell <- split(z, list(z$structure,z$g,z$design),sep=":")
getcell <- function(s,g,d) {
    v <- bycell[[paste(s,g,d,sep=":")]]
    stopifnot(identical(v$batch,seq_len(batches)))
    v
}
nse <- function(x) sd(x)/sqrt(length(x))
critical <- function(family) qt(1-.05/(2*family),batches-1)
save_result <- function(x, file) write.csv(x,file.path(out,file),row.names=FALSE)
points <- do.call(rbind,lapply(bycell,function(x) {
    rmse <- sqrt(mean(x$mse))
    data.frame(structure=x$structure[1],design=x$design[1],strength=x$strength[1],
               bias=mean(x$bias),mcse_bias=nse(x$bias),mse=mean(x$mse),rmse=rmse,
               mcse_rmse=nse(x$mse)/(2*rmse))
}))
save_result(points,"performance.csv")

# Simultaneous bounds remain valid for the point-minimal observed cluster from the nine.
endpoint_family <- length(structures)*(length(pools)-1L)*2L
grid_family <- length(structures)*length(clusters)*length(grid)
rank_family <- length(structures)*choose(length(clusters),2)
g35 <- match(.35,round(grid,4))
contrasts <- list(); endpoint <- list(); rankings <- list()
for (s in structures) {
    for (g in seq_along(grid)) {
        local <- getcell(s,g,"local_search")
        rlocal <- sqrt(mean(local$mse))
        for (d in setdiff(pools,"local_search")) {
            alt <- getcell(s,g,d)
            ralt <- sqrt(mean(alt$mse))
            mse_gap <- mean(local$mse-alt$mse)
            se <- nse(local$mse-alt$mse)
            if (d %in% clusters) {
                width <- critical(grid_family)*se
                contrasts[[length(contrasts)+1L]] <- data.frame(structure=s,design=d,strength=grid[g],
                    local_minus_other_mse=mse_gap,mcse_mse_difference=se,simultaneous_low=mse_gap-width,
                    simultaneous_high=mse_gap+width)
            }
            if (g==g35) {
                gaps <- c(rmse=rlocal-ralt,bias=mean(local$bias-alt$bias))
                ses <- c(rmse=nse(local$mse/(2*rlocal)-alt$mse/(2*ralt)),bias=nse(local$bias-alt$bias))
                width <- critical(endpoint_family)*ses
                endpoint[[length(endpoint)+1L]] <- data.frame(structure=s,other=d,measure=names(gaps),
                    local=c(rlocal,mean(local$bias)),other_estimate=c(ralt,mean(alt$bias)),local_minus_other=gaps,
                    paired_mcse=ses,simultaneous_low=gaps-width,simultaneous_high=gaps+width)
            }
        }
    }
    for (pair in combn(clusters,2,simplify=FALSE)) {
        a <- getcell(s,g35,pair[1])$mse
        b <- getcell(s,g35,pair[2])$mse
        delta <- mean(a-b)
        width <- critical(rank_family)*nse(a-b)
        rankings[[length(rankings)+1L]] <- data.frame(structure=s,design1=pair[1],design2=pair[2],
            mse_difference=delta,paired_mcse=nse(a-b),simultaneous_low=delta-width,simultaneous_high=delta+width)
    }
}
contrasts <- do.call(rbind,contrasts)
endpoint <- do.call(rbind,endpoint)
rankings <- do.call(rbind,rankings)
save_result(contrasts,"grid_comparisons.csv")
save_result(endpoint,"moderate_comparisons.csv")
save_result(rankings,"cluster_ordering.csv")

crossings <- list()
for(s in structures) for(d in clusters) {
    x <- contrasts[contrasts$structure==s & contrasts$design==d,]
    x <- x[order(x$strength),]
    v <- x$local_minus_other_mse
    switches <- which(v[-length(v)] < 0 & v[-1] >= 0)
    backwards <- which(v[-length(v)] >= 0 & v[-1] < 0)
    if (length(switches)==0L || length(backwards)>0L || length(switches)>1L) {
        stop(sprintf("Inspect possible nonmonotone or absent crossing for %s / %s",s,d))
    }
    i <- switches[1]
    estimate <- x$strength[i]-v[i]*diff(x$strength[i+(0:1)])/diff(v[i+(0:1)])
    lower <- max(x$strength[x$strength <= estimate & x$simultaneous_high < 0])
    upper <- min(x$strength[x$strength >= estimate & x$simultaneous_low > 0])
    stopifnot(is.finite(lower),is.finite(upper))
    crossings[[length(crossings)+1L]] <- data.frame(structure=s,cluster=d,interpolated=estimate,
        grid_lower=x$strength[i],grid_upper=x$strength[i+1L],resolved_lower=lower,resolved_upper=upper)
}
save_result(do.call(rbind,crossings),"crossings.csv")
cat(sprintf("Grid MSE family %d, fixed-strength RMSE and bias family %d, cluster ranking family %d. df %d.\n",
            grid_family,endpoint_family,rank_family,batches-1L))
