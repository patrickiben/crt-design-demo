# Check the spatial effect: draw it 20,000 times from the site copy's own setup and compare with the target. Usage: Rscript field_check.R <script> <range_km>
a <- commandArgs(TRUE); L <- readLines(a[1]); stop_at <- grep("^logit <- function|^logit<-function", L)[1] - 1
Sys.setenv(CCR_VARSTRUCT = "spatial", CCR_RANGE_KM = a[2]); eval(parse(text = L[1:stop_at]))
sig <- sqrt(0.05 * (pi^2/3) / (1 - 0.05)); set.seed(1); U <- replicate(20000, spatial_u(sig))
Dn <- D; diag(Dn) <- Inf; nn <- apply(Dn, 1, which.min); far <- which(D > 300, arr.ind = TRUE)[1, ]
r_nn <- sapply(1:n, function(i) cor(U[i, ], U[nn[i], ])); th_nn <- 0.5 * exp(-D[cbind(1:n, nn)] / as.numeric(a[2]))
cat(sprintf("range %s km: site variance mean %.4f (target %.4f) | nearest-neighbor correlation, median %.3f (target %.3f) | a pair %.0f km apart: %.3f (target %.3f)\n",
  a[2], mean(apply(U, 1, var)), sig^2, median(r_nn), median(th_nn), D[far[1], far[2]], cor(U[far[1], ], U[far[2], ]), 0.5 * exp(-D[far[1], far[2]] / as.numeric(a[2]))))
