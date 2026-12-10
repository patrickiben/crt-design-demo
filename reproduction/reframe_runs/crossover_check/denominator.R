#!/usr/bin/env Rscript
# Paired delta-method precision for differences between the two descriptive
# within-cell interpolants. Treat the selected adjacent endpoints as fixed.
b <- read.csv("crossing_brackets.csv")
src <- if (file.exists("production_batches.csv")) "production_batches.csv" else "production_batches.csv.gz"
x <- read.csv(src)
B <- length(unique(x$batch))
tc <- qt(.975,B-1)
key <- c("structure","design_site","design_cluster")
calc <- function(y) {
    if (nrow(y)!=2L || !all(y$raw_changes==1L)) stop("Ambiguous sign changes")
    rows <- subset(x,structure==y$structure[1] & design %in% c(y$design_site[1], y$design_cluster[1]))
    interp <- function(which_count) {
        r <- y[y$denom==which_count,]
        d <- rows[rows$denom==which_count,]
        paired <- function(cval) {
            t <- d[d$strength==round(cval,3),]
            sr <- t[t$design==r$design_site,]; cl <- t[t$design==r$design_cluster,]
            stopifnot(nrow(sr)==B,nrow(cl)==B,all(sort(sr$batch)==sort(cl$batch)))
            sr$mse[order(sr$batch)]-cl$mse[order(cl$batch)]
        }
        l <- paired(r$raw_left); h <- paired(r$raw_right)
        ml <- mean(l); mh <- mean(h); width <- r$raw_right-r$raw_left
        root <- r$raw_left-width*ml/(mh-ml)
        stopifnot(abs(root-r$linear_descriptive_root)<.0000006)
        influence <- width*(-mh*(l-ml)+ml*(h-mh))/(mh-ml)^2
        list(root=root,influence=influence)
    }
    o <- interp("original"); h <- interp("distinct_children")
    dif <- h$root-o$root; se <- sd(h$influence-o$influence)/sqrt(B)
    data.frame(y[1,key],orig_interp=o$root,distinct_interp=h$root,
               distinct_minus_orig=dif,mcse_paired_shift=se,
               pointwise_lower=dif-tc*se,pointwise_upper=dif+tc*se)
}
z <- do.call(rbind,lapply(split(b,interaction(b[key],drop=TRUE)),calc))
z <- z[do.call(order,z[key]),]
write.csv(z,"denominator_sensitivity.csv",row.names=FALSE)
cat("Shift range and MCSE range for descriptive interpolation:\n")
print(rbind(shift=range(z$distinct_minus_orig),mcse=range(z$mcse_paired_shift)))
