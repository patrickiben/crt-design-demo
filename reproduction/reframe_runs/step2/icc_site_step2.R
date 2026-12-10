#!/usr/bin/env Rscript
# Public-data edition. ICC extension of PROPOSED_estimand_and_calibration_MAP.R, added 2026-10-18 (deposit v1.2).
# Question (referee finding G5-stats-01): every deposited DGM is pure binomial with no between-site variance,
# so every coverage, size and power figure assumes ICC = 0. This adds a site-level random intercept
# u_i ~ N(0, sigma^2) to the latent log-odds BEFORE the contamination blend (a site's own follow-up deviation
# from its baseline survey, carried by mobility like the rest of its log-odds), and analyses each replicate two
# ways from ONE fit: the deposited binomial GLM (model-based SE), and the quasi-binomial correction of the same
# fit (SE scaled by the Pearson dispersion, t reference on the residual df), which is the standard remedy for
# site-level extra-binomial variation when the site is the unit of randomization.
# Setup lines are copied from the deposited script so the candidate space and the three design pools are the
# deposited ones (same seed, same RNG order).
suppressWarnings(suppressMessages({ library(stats); library(parallel); library(lme4) }))
set.seed(20260610)
CACHE <- Sys.getenv("CCR_CACHE", "cache"); OUT <- Sys.getenv("CCR_OUT", "."); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
VS <- Sys.getenv("CCR_VARSTRUCT", "iid"); CELLS <- Sys.getenv("CCR_CELLS", "all")   # STEP 2: variance structure and cell subset
pr <- readRDS(file.path(CACHE, "map_pr_uganda.rds"))
if (is.null(pr$prev)) pr$prev <- pr$positive/pr$examined
w <- pr[is.finite(pr$year_start)&pr$year_start>=2009&is.finite(pr$latitude)&is.finite(pr$longitude)&is.finite(pr$examined)&pr$examined>0&is.finite(pr$prev), c("latitude","longitude","examined","prev","year_start")]
names(w) <- c("lat","lon","mass","prev","year")
w$key <- paste(round(w$lat,3), round(w$lon,3))
w <- do.call(rbind, lapply(split(w,w$key), function(g) data.frame(
  lat=g$lat[1], lon=g$lon[1], mass=sum(g$mass),
  prev=sum(g$prev*g$mass)/sum(g$mass), year=max(g$year))))
v <- data.frame(code = seq_len(nrow(w)), lon = w$lon, lat = w$lat, dens = w$mass, p0 = w$prev, N = w$mass)
v <- v[stats::complete.cases(v[, c("lon","lat","dens","p0","N")]) & v$N >= 30 & v$p0 > 0 & v$p0 < 1, ]
v$strat <- as.integer(v$lat >= median(v$lat)) + 1L
n <- nrow(v); stopifnot(n == 57)
hav <- function(la1, lo1, la2, lo2) { R <- 6371; toR <- pi/180; dphi <- (la2-la1)*toR; dl <- (lo2-lo1)*toR
  a <- sin(dphi/2)^2 + cos(la1*toR)*cos(la2*toR)*sin(dl/2)^2; 2*R*asin(pmin(1, sqrt(a))) }
D <- matrix(0, n, n); for (i in 1:n) for (j in 1:n) if (i != j) D[i,j] <- hav(v$lat[i], v$lon[i], v$lat[j], v$lon[j])
Dfloor <- pmax(D, 0.05); diag(Dfloor) <- Inf
G <- outer(v$dens, v$dens) / (Dfloor^2); diag(G) <- 0
kappa <- 0.5 * rowSums(G); kappa[kappa <= 0] <- 1
# STEP 2 (2026-12-02): half the latent variance as a smooth spatial effect, exponential correlation exp(-d / RANGE_KM),
# built from great-circle distances, the same for every design; the other half independent at the site.
RANGE_KM <- as.numeric(Sys.getenv("CCR_RANGE_KM", "NA"))
if (VS == "spatial") { stopifnot(is.finite(RANGE_KM), RANGE_KM > 0); CHOL <- t(chol(exp(-D / RANGE_KM) + diag(1e-10, n))) }
spatial_u <- function(sd_total) sqrt(sd_total^2/2) * as.numeric(CHOL %*% rnorm(n)) + rnorm(n, 0, sqrt(sd_total^2/2))
strata <- split(seq_len(n), v$strat)
rand_alloc <- function() { a <- integer(n); for (idx in strata) a[idx] <- sample(rep(c(1L, 0L), length.out = length(idx))); a }
POOL <- 6000
A <- vapply(seq_len(POOL), function(.) rand_alloc(), integer(n))
zc <- function(x) (x - mean(x)) / sd(x)
covmat <- cbind(zc(v$p0), zc(log(v$dens)))
bal_score <- function(a) { T <- a == 1; C <- a == 0; sum(abs(colMeans(covmat[T,,drop=FALSE]) - colMeans(covmat[C,,drop=FALSE]))) }
contam_vec <- 2 * colSums(A * (G %*% (1 - A)))
bal_vec    <- apply(A, 2, bal_score)
SR_pool  <- seq_len(POOL)
CR_pool  <- which(bal_vec <= quantile(bal_vec, 0.25))
CRR_pool <- order(rank(bal_vec) + rank(contam_vec))[1:40]
cat(sprintf("pools: SR %d CR %d CRR %d | mean leakage SR %.4g CRR %.4g (deposited 3.89e6 / 5.32e5)\n",
            length(SR_pool), length(CR_pool), length(CRR_pool), mean(contam_vec[SR_pool]), mean(contam_vec[CRR_pool])))

logit <- function(p) log(p/(1-p)); expit <- function(x) 1/(1+exp(-x))
simulate_outcomes <- function(a, delta, cstrength, sigma) {
  eta0   <- logit(v$p0) + (if (VS == "spatial") spatial_u(sigma) else rnorm(n, 0, sigma)) + delta * a      # sigma = 0 reproduces the deposited DGM; STEP 2: spatial option
  crossG <- G * outer(a, a, function(x,y) as.numeric(x != y))
  E      <- rowSums(crossG)
  s      <- 1 - exp(-E / kappa)
  etabar_cross <- ifelse(E > 0, (crossG %*% eta0)[,1] / E, eta0)
  eta <- (1 - cstrength*s)*eta0 + (cstrength*s)*etabar_cross
  lbar  <- ifelse(E > 0, (crossG %*% logit(v$p0))[,1] / E, logit(v$p0))
  list(y = rbinom(n, v$N, expit(eta)), B = s, s = s, dspill = s * (lbar - logit(v$p0)))
}
# one fit, two inferences: binomial (deposited) and quasi-binomial (dispersion-scaled SE, t on residual df)
estimate2 <- function(y, a, core_keep = NULL, expo = NULL) {
  df <- data.frame(y = y, N = v$N, arm = a, strat = factor(v$strat), p0 = qlogis(v$p0))
  if (!is.null(expo)) { df$s <- expo$s; df$dspill <- expo$dspill }
  if (!is.null(core_keep)) df <- df[core_keep, ]
  if (length(unique(df$arm)) < 2) return(rep(NA, 15))
  terms <- c("arm", if (length(unique(df$strat)) >= 2) "strat", "p0", if (!is.null(expo)) c("s", "arm:s", "dspill"))
  fit <- tryCatch(suppressWarnings(glm(reformulate(terms, response = "cbind(y, N - y)"), family = binomial, data = df)), error = function(e) NULL)
  if (is.null(fit)) return(rep(NA, 15))
  cf <- summary(fit)$coefficients
  if (!"arm" %in% rownames(cf) || !is.finite(cf["arm","Std. Error"])) return(rep(NA, 15))
  est <- cf["arm","Estimate"]; se <- cf["arm","Std. Error"]
  rdf <- fit$df.residual
  phi <- if (rdf > 0) sum(residuals(fit, type = "pearson")^2) / rdf else NA
  seq_ <- se * sqrt(max(phi, 1))            # quasi-binomial; dispersion floored at 1 (never narrower than binomial)
  tq <- qt(0.975, rdf)
  out <- c(est, est - 1.96*se, est + 1.96*se, 2*pnorm(-abs(est/se)),
           est - tq*seq_, est + tq*seq_, 2*pt(-abs(est/seq_), rdf))
  # (3) GLMM: observation-level (= site-level) random intercept, Wald interval; the model of the DGM when sigma > 0
  df$site <- factor(seq_len(nrow(df)))
  gm <- tryCatch(suppressWarnings(suppressMessages(glmer(reformulate(c(terms, "(1|site)"), response = "cbind(y, N - y)"),
            family = binomial, data = df, nAGQ = 1, control = glmerControl(calc.derivs = FALSE)))), error = function(e) NULL)
  g3 <- rep(NA, 4)
  if (!is.null(gm)) { cg <- summary(gm)$coefficients
    if ("arm" %in% rownames(cg)) { e3 <- cg["arm","Estimate"]; s3 <- cg["arm","Std. Error"]
      g3 <- c(e3, e3 - 1.96*s3, e3 + 1.96*s3, 2*pnorm(-abs(e3/s3))) } }
  # (4) site-level summary analysis (Hayes and Moulton): OLS on empirical logits, t reference on residual df
  df$el <- log((df$y + 0.5) / (df$N - df$y + 0.5))
  lm4 <- tryCatch(lm(reformulate(terms, response = "el"), data = df), error = function(e) NULL)
  g4 <- rep(NA, 4)
  if (!is.null(lm4)) { cl <- summary(lm4)$coefficients
    if ("arm" %in% rownames(cl)) { e4 <- cl["arm","Estimate"]; s4 <- cl["arm","Std. Error"]; t4 <- qt(0.975, lm4$df.residual)
      g4 <- c(e4, e4 - t4*s4, e4 + t4*s4, 2*pt(-abs(e4/s4), lm4$df.residual)) } }
  c(out, g3, g4)
}
cell <- function(design, est_name, delta, cc, sigma, nrep, seed) {
  set.seed(seed)
  pool <- list(SR = SR_pool, CR = CR_pool, CRR = CRR_pool)[[design]]
  M <- matrix(NA_real_, nrep, 15)
  for (r in 1:nrep) {
    a <- A[, pool[sample(length(pool), 1)]]
    sim <- simulate_outcomes(a, delta, cc, sigma)
    keep <- if (est_name == "corezone") which(sim$B <= quantile(sim$B, 0.70)) else NULL
    expo <- if (est_name == "adjusted") list(s = sim$s, dspill = sim$dspill) else NULL
    M[r, ] <- tryCatch(estimate2(sim$y, a, keep, expo), error = function(e) rep(NA, 15))
  }
  ok <- stats::complete.cases(M[, 1:7]); g <- ok & stats::complete.cases(M[, 8:11]); l <- ok & stats::complete.cases(M[, 12:15])
  cv <- function(rows, lo, hi) mean(M[rows, lo] <= delta & M[rows, hi] >= delta)
  data.frame(design = design, estimator = est_name, delta = delta, c = cc, sigma = round(sigma, 4),
             icc = round(sigma^2 / (sigma^2 + pi^2/3), 3), n_ok = sum(ok), n_glmm = sum(g), n_lm = sum(l),
             bias = mean(M[ok,1]) - delta, rmse = sqrt(mean((M[ok,1] - delta)^2)),
             cover_binom = cv(ok, 2, 3), reject_binom = mean(M[ok,4] < 0.05),
             cover_quasi = cv(ok, 5, 6), reject_quasi = mean(M[ok,7] < 0.05),
             bias_glmm = mean(M[g,8]) - delta, rmse_glmm = sqrt(mean((M[g,8] - delta)^2)), cover_glmm = cv(g, 9, 10), reject_glmm = mean(M[g,11] < 0.05),
             bias_lm = mean(M[l,12]) - delta, rmse_lm = sqrt(mean((M[l,12] - delta)^2)), cover_lm = cv(l, 13, 14), reject_lm = mean(M[l,15] < 0.05))
}
NREP <- as.integer(Sys.getenv("NREP", "1000"))
ICC <- c(0, 0.02, 0.05, 0.10); SIG <- sqrt(ICC * (pi^2/3) / (1 - ICC))
grid <- expand.grid(design = c("SR","CR","CRR"), est = c("naive","corezone","adjusted"),
                    delta = c(0, log(0.5)), c = c(0, 0.35), sigma = SIG, stringsAsFactors = FALSE)
grid$seed <- 777000 + seq_len(nrow(grid))
# STEP 2: seeds are assigned on the full deposited grid above, then cells are subset, so each cell keeps its deposited seed
if (CELLS == "repro")   grid <- grid[grid$design %in% c("SR","CRR") & grid$est %in% c("naive","corezone") & abs(grid$delta - log(0.5)) < 1e-12 & abs(grid$c - 0.35) < 1e-12 & abs(grid$sigma - SIG[3]) < 1e-12, ]
if (CELLS == "spatial") grid <- grid[abs(grid$sigma - SIG[3]) < 1e-12, ]
T0 <- Sys.time()
cat(sprintf("%d cells x %d replicates on %s cores\n", nrow(grid), NREP, Sys.getenv("CCR_CORES", "8")))
res <- mclapply(seq_len(nrow(grid)), function(k) { r <- with(grid[k, ], cell(design, est, delta, c, sigma, NREP, seed))   # STEP 2: progress line per cell
  cat(sprintf("cell %d of %d done (%s %s delta=%.3f c=%.2f) at %.0f s\n", k, nrow(grid), grid$design[k], grid$est[k], grid$delta[k], grid$c[k], as.numeric(difftime(Sys.time(), T0, units="secs")))); r },
                mc.cores = as.integer(Sys.getenv("CCR_CORES", "8")), mc.preschedule = FALSE)
bad <- vapply(res, function(x) !is.data.frame(x), logical(1)); if (any(bad)) stop("cells failed: ", sum(bad))
out <- do.call(rbind, res)
num <- vapply(out, is.numeric, logical(1)); out[num] <- lapply(out[num], function(x) round(x, 4))
TAG <- sprintf("step2_site_%s_%s_range%s_nrep%d", VS, CELLS, if (VS == "spatial") RANGE_KM else "none", NREP)   # STEP 2: own file names
write.csv(cbind(out, seed = grid$seed, varstruct = VS, range_km = RANGE_KM, nrep = NREP), file.path(OUT, paste0(TAG, ".csv")), row.names = FALSE)
alt <- out[out$delta != 0, ]; nul <- out[out$delta == 0, ]
tab <- merge(alt[, c("design","estimator","c","icc","bias","rmse","bias_glmm","rmse_glmm","bias_lm","rmse_lm","cover_binom","cover_quasi","cover_glmm","cover_lm","reject_binom","reject_quasi","reject_glmm","reject_lm")],
             nul[, c("design","estimator","c","icc","reject_binom","reject_quasi","reject_glmm","reject_lm")],
             by = c("design","estimator","c","icc"), suffixes = c("_power","_size"))
tab <- tab[order(tab$c, tab$estimator, tab$icc, tab$design), ]
print(tab, row.names = FALSE)
write.csv(tab, file.path(OUT, paste0(TAG, "_table.csv")), row.names = FALSE)
cat(sprintf("wrote %s.csv after %.0f s\n", TAG, as.numeric(difftime(Sys.time(), T0, units="secs"))))
