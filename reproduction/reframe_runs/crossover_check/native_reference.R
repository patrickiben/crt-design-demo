# Independent check against the deposited outcome generators for nine crossover cells.
# Usage: Rscript --vanilla native_reference.R (from any directory).
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
folder <- dirname(normalizePath(sub("^--file=", "", file_arg)))
setwd(normalizePath(file.path(folder, "../..")))
Sys.setenv(CCR_CACHE = normalizePath("cache"), CCR_OUT = tempdir(),
           CCR_RANGE_KM = 50, CCR_VARSTRUCT = "spatial")
original <- function(file) {
  env <- new.env(parent = globalenv())
  for (expr in parse(file)) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && identical(expr[[2]], as.name("cell"))) break
    eval(expr, env)
  }
  env
}
S <- original("reframe_runs/step2/icc_site_step2.R")
K <- original("reframe_runs/step4/icc_objectives_step4.R")
dup <- c(2154L, 2078L, 2800L)
for (e in list(S, K)) {
  repeated <- match(dup, e$v$N)
  stopifnot(!anyNA(repeated), sum(e$v$N %in% dup) == 3L)
  e$v$N[repeated] <- e$v$N[repeated] / 2
  stopifnot(sum(e$v$N) == 10281L)
}
delta <- log(0.5)
tau <- sqrt(0.05 / 0.95 * pi^2 / 3)
trial <- function(design, cval, env, seed, reps) {
  set.seed(seed)
  b <- qlogis(env$v$p0)
  stratum <- as.numeric(as.factor(env$v$strat))
  err <- numeric(reps)
  for (j in seq_len(reps)) {
    if (design == "SR") {
      a <- env$A[, sample(env$SR_pool,1)]
      cl <- seq_along(a)
    } else {
      alloc <- env$draw(design)
      a <- env$A_ds[,alloc]
      cl <- env$CL[,alloc]
    }
    if (runif(1) < 0.5) a <- 1 - a
    outcomes <- if (design == "SR") env$simulate_outcomes(a,delta,cval,tau) else env$simulate_outcomes(a,cl,delta,cval,tau)
    y <- outcomes$y
    el <- log((y + 0.5)/(env$v$N - y + 0.5))
    cluster_means <- rowsum(cbind(arm=a,stratum=stratum,baseline=b,el=el),cl) / drop(rowsum(rep(1,length(a)),cl))
    X <- cbind(1,cluster_means[,c("arm","stratum","baseline")])
    est <- unname(lm.fit(X,cluster_means[,"el"])$coefficients["arm"])
    if (j == 1) {
      ref <- if(design == "SR") env$estimate2(y,a)[12] else env$estimate3(y,a,cl)[13]
      stopifnot(isTRUE(all.equal(unname(ref), est, tolerance=1e-10)))
    }
    err[j] <- est - delta
  }
  data.frame(design=design,c=cval,reps=reps,rmse=sqrt(mean(err^2)), mse=mean(err^2),mse_mcse=sd(err^2)/sqrt(reps))
}
grid <- expand.grid(design=c("SR","SR-K8","FULL"),c=c(.125,.20,.30), stringsAsFactors=FALSE)
run <- function(i) trial(grid$design[i],grid$c[i],if(grid$design[i]=="SR") S else K,432010+i,4000)
res <- do.call(rbind, parallel::mclapply(seq_len(nrow(grid)), run, mc.cores=3L))
production <- read.csv(file.path(folder, "design_performance.csv"))
production <- subset(production, structure == "shared50" & denom == "distinct_children")
matches <- match(paste(res$design, res$c), paste(production$design, production$strength))
stopifnot(!anyNA(matches))
ref <- production[matches, ]
res$production_rmse <- ref$rmse
combined_se <- sqrt(res$mse_mcse^2 + (2 * ref$rmse * ref$mcse_rmse)^2)
res$mse_difference_in_combined_mcse <- (res$mse - ref$mse) / combined_se
print(res)
write.csv(res, file.path(folder, "native_reference.csv"), row.names = FALSE)
