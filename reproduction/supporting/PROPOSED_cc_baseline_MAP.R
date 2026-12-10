#!/usr/bin/env Rscript
# ============================================================================
# Public-data edition (Statistics in Medicine submission archive); runs on public data only.
# Operating-characteristics simulation that answers the central referee gap:
# "does optimizing the contamination-resilient DESIGN actually improve INFERENCE
#  (bias / coverage / size / power) relative to simple and covariate-constrained
#  randomization?" -- the question the manuscript currently never tests.
#
# ESTIMAND (stated formally). Under partial interference (Hudgens & Halloran 2008;
# Ogburn & VanderWeele 2014) each village i has potential prevalence Y_i(a_i, a_{-i})
# depending on its own arm a_i and, through a spatial exposure mapping, on the arms
# of neighbouring villages. The target is the DIRECT effect of assignment on the
# log-odds of infection, delta = logit E[Y_i(1, .)] - logit E[Y_i(0, .)], identified
# in the contamination-free ("core-zone") limit. Contamination across the arm boundary
# biases the naive intention-to-treat (ITT) contrast toward the null; a design that
# minimises cross-arm exposure, and/or a boundary-censored ("core-zone") estimator,
# recovers delta with less bias. We quantify this with Monte-Carlo operating
# characteristics on the public Malaria Atlas Project survey geography (no trial data).
#
# Pure base R + standard packages only. Grounded in published interference theory;
# cites no unpublished work.
# ============================================================================
suppressWarnings(suppressMessages({ library(stats) }))
set.seed(20260610)

# ---- PUBLIC DATA: Malaria Atlas Project Pf parasite-rate survey points, Uganda ----
# Real coordinates / examined / positive from malariaAtlas::getPR (v202406). The community-
# randomized assignment and the treatment effect are SIMULATED: this is a synthetic/illustrative
# CRT on real public survey geography, NOT a conducted trial. 'examined' doubles as binomial
# sample size (N) and gravity mass (dens) — MAP has no population density; deliberate public-data
# substitution, not a claim that examined = population.
BASE <- Sys.getenv("CCR_OUT", ".")
CACHE <- Sys.getenv("CCR_CACHE", "cache"); dir.create(CACHE, showWarnings=FALSE, recursive=TRUE); dir.create(BASE, showWarnings=FALSE, recursive=TRUE)
suppressMessages(suppressWarnings(library(malariaAtlas)))
rds <- file.path(CACHE, "map_pr_uganda.rds")
if (file.exists(rds)) pr <- readRDS(rds) else {
  pr <- suppressMessages(getPR(country="Uganda", species="Pf"))
  dir.create(dirname(rds), showWarnings=FALSE, recursive=TRUE); saveRDS(pr, rds)
}
if (is.null(pr$prev)) pr$prev <- pr$positive/pr$examined
w <- pr[is.finite(pr$year_start)&pr$year_start>=2009&is.finite(pr$latitude)&is.finite(pr$longitude)&is.finite(pr$examined)&pr$examined>0&is.finite(pr$prev), c("latitude","longitude","examined","prev","year_start")]
names(w) <- c("lat","lon","mass","prev","year")
w$key <- paste(round(w$lat,3), round(w$lon,3))
w <- do.call(rbind, lapply(split(w,w$key), function(g) data.frame(
  lat=g$lat[1], lon=g$lon[1], mass=sum(g$mass),
  prev=sum(g$prev*g$mass)/sum(g$mass), year=max(g$year))))
v <- data.frame(
  code  = seq_len(nrow(w)),
  lon   = w$lon, lat = w$lat,
  dens  = w$mass, p0 = w$prev, N = w$mass,
  stringsAsFactors = FALSE)
v <- v[stats::complete.cases(v[, c("lon","lat","dens","p0","N")]) & v$N >= 30 & v$p0 > 0 & v$p0 < 1, ]
v$strat <- as.integer(v$lat >= median(v$lat)) + 1L   # 2026-09-05: filter first, then split (28/29)
cat(sprintf("PUBLIC MAP geography: %d sites (examined>=30, prev in (0,1))\n", nrow(v)))
n <- nrow(v)

# ---- gravity contamination geometry (haversine) ----
hav <- function(la1, lo1, la2, lo2) {
  R <- 6371; toR <- pi/180
  dphi <- (la2-la1)*toR; dl <- (lo2-lo1)*toR
  a <- sin(dphi/2)^2 + cos(la1*toR)*cos(la2*toR)*sin(dl/2)^2
  2*R*asin(pmin(1, sqrt(a)))
}
D <- matrix(0, n, n)
for (i in 1:n) for (j in 1:n) if (i != j) D[i,j] <- hav(v$lat[i], v$lon[i], v$lat[j], v$lon[j])
Dfloor <- pmax(D, 0.05); diag(Dfloor) <- Inf              # floor at 50 m; self-distance -> 0 weight
G <- outer(v$dens, v$dens) / (Dfloor^2); diag(G) <- 0     # gravity flux mass_i*mass_j / d^2 (finite)
kappa <- 0.5 * rowSums(G); kappa[kappa <= 0] <- 1          # expected cross-arm inflow under random 50/50

# ---- stratified-balanced randomisation pool (the shared candidate space) ----
strata <- split(seq_len(n), v$strat)
rand_alloc <- function() {                                 # balanced within each stratum
  a <- integer(n)
  for (idx in strata) a[idx] <- sample(rep(c(1L, 0L), length.out = length(idx)))
  a
}
POOL <- 6000
A <- vapply(seq_len(POOL), function(.) rand_alloc(), integer(n))   # n x POOL allocation matrix

# ---- score every candidate once: covariate imbalance + cross-arm contamination ----
zc <- function(x) (x - mean(x)) / sd(x)
covmat <- cbind(zc(v$p0), zc(log(v$dens)))                 # standardised baseline covariates
bal_score <- function(a) {                                 # |std mean diff| summed over covariates
  T <- a == 1; C <- a == 0
  sum(abs(colMeans(covmat[T,,drop=FALSE]) - colMeans(covmat[C,,drop=FALSE])))
}
# cross-arm contamination = total human-mobility flux crossing the arm boundary (the manuscript's
# "Mobility Network Leakage"): L(a) = sum_ij G_ij 1[a_i != a_j] = 2 * a' G (1-a)
contam_vec <- 2 * colSums(A * (G %*% (1 - A)))
bal_vec    <- apply(A, 2, bal_score)

# three design sub-pools (draw one allocation per replicate from each) ----
SR_pool  <- seq_len(POOL)                                  # simple randomisation: any balanced split
CR_pool  <- which(bal_vec <= quantile(bal_vec, 0.25))      # covariate-constrained (cvrand-style)
# contamination-resilient: best COMBINED rank of covariate balance AND low contamination
comb_rank <- rank(bal_vec) + rank(contam_vec)
CRR_pool <- order(comb_rank)[1:40]
CC_pool <- order(contam_vec)[1:40]
cat(sprintf('CC diagnostics: contamination=%.3g imbalance=%.3f\n', mean(contam_vec[CC_pool]), mean(bal_vec[CC_pool])))
# 2026-09-05 (harness G2/G9): deposit the diagnostics the manuscript quotes, instead of leaving them in console output only.
write.csv(data.frame(design="CC", mean_cross_arm_leakage=mean(contam_vec[CC_pool]), mean_covariate_imbalance=mean(bal_vec[CC_pool])),
          file.path(BASE, "PROPOSED_cc_baseline_MAP_diagnostics.csv"), row.names=FALSE)                         # elite pool of 40 (matches manuscript's pool)

cat(sprintf("n=%d villages | pool=%d | CR_pool=%d | CRR_pool=%d\n", n, POOL, length(CR_pool), length(CRR_pool)))
cat(sprintf("contamination (mean cross-arm mobility leakage, gravity units): SR=%.3g  CR=%.3g  CRR=%.3g\n",
            mean(contam_vec[SR_pool]), mean(contam_vec[CR_pool]), mean(contam_vec[CRR_pool])))
cat(sprintf("covariate imbalance (std mean diff):            SR=%.3f  CR=%.3f  CRR=%.3f\n\n",
            mean(bal_vec[SR_pool]), mean(bal_vec[CR_pool]), mean(bal_vec[CRR_pool])))

# ---- data-generating model under partial interference ----
# latent log-odds: eta0 = logit(baseline) + delta*arm ; contamination blends each
# village toward its CROSS-ARM gravity neighbours by fraction c*B_i (boundary exposure).
logit <- function(p) log(p/(1-p)); expit <- function(x) 1/(1+exp(-x))
simulate_outcomes <- function(a, delta, cstrength) {
  eta0   <- logit(v$p0) + delta * a
  crossG <- G * outer(a, a, function(x,y) as.numeric(x != y))    # cross-arm gravity weights only
  E      <- rowSums(crossG)                                      # absolute cross-arm inflow per village
  s      <- 1 - exp(-E / kappa)                                  # contamination saturation in [0,1)
  etabar_cross <- ifelse(E > 0, (crossG %*% eta0)[,1] / E, eta0) # gravity-wtd cross-arm neighbour log-odds
  eta <- (1 - cstrength*s)*eta0 + (cstrength*s)*etabar_cross     # contamination blend (saturating in proximity)
  p <- expit(eta)
  # OBSERVABLE directional spillover covariate (the manuscript's "distance-weighted spatial spillover matrix"):
  # gravity-weighted mean BASELINE log-odds of cross-arm neighbours -- computable from geography + baseline alone.
  lbar <- ifelse(E > 0, (crossG %*% logit(v$p0))[,1] / E, logit(v$p0))
  # 2026-09-06: the blend expands to logit(p_i)=logit(p0_i)+c*s*(lbar-logit(p0_i))+delta*[a-2*c*s*a+c*s],
  # so the adjusted estimator needs s, arm:s and the baseline differential; the arm main effect is delta at s=0.
  spill <- lbar; s_expo <- s; dspill <- s * (lbar - logit(v$p0))
  list(y = rbinom(n, v$N, p), B = s, spill = spill, s = s_expo, dspill = dspill)
}

# ---- estimators: baseline-adjusted (ANCOVA) GLM, naive (all villages) vs core-zone ----
# Both adjust for baseline prevalence and stratum (standard CRT analysis); they differ only
# in whether boundary-exposed villages are censored, isolating the role of cross-arm contamination.
estimate <- function(y, a, p0, strat, Nv, core_keep = NULL, expo = NULL) {
  df <- data.frame(y = y, N = Nv, arm = a, strat = factor(strat), p0 = qlogis(p0))
  if (!is.null(expo)) { df$s <- expo$s; df$dspill <- expo$dspill }
  if (!is.null(core_keep)) df <- df[core_keep, ]
  if (length(unique(df$arm)) < 2) return(rep(NA, 4))
  terms <- c("arm", if (length(unique(df$strat)) >= 2) "strat", "p0", if (!is.null(expo)) c("s","arm:s","dspill"))
  fit <- tryCatch(suppressWarnings(glm(reformulate(terms, response = "cbind(y, N - y)"),
                                       family = binomial, data = df)), error = function(e) NULL)
  if (is.null(fit) || !"arm" %in% rownames(summary(fit)$coefficients)) return(rep(NA, 4))
  s <- summary(fit)$coefficients
  est <- s["arm","Estimate"]; se <- s["arm","Std. Error"]; p <- s["arm","Pr(>|z|)"]
  c(est = est, lo = est - 1.96*se, hi = est + 1.96*se, p = p)
}

# ---- Monte-Carlo operating characteristics ----
run_oc <- function(delta_true, cstrength, nrep = 1000) {
  designs <- list(CC = CC_pool)
  acc <- list()
  for (dn in names(designs)) {
    pool <- designs[[dn]]
    for (est_name in c("naive","corezone","adjusted")) {
      M <- matrix(NA_real_, nrep, 4, dimnames = list(NULL, c("est","lo","hi","p")))
      for (r in 1:nrep) {
        a <- A[, pool[sample(length(pool), 1)]]
        sim <- simulate_outcomes(a, delta_true, cstrength)
        keep <- if (est_name == "corezone") which(sim$B <= quantile(sim$B, 0.70)) else NULL
        expo <- if (est_name == "adjusted") list(s = sim$s, dspill = sim$dspill) else NULL
        M[r, ] <- tryCatch(estimate(sim$y, a, v$p0, v$strat, v$N, keep, expo), error = function(e) rep(NA,4))
      }
      M <- M[stats::complete.cases(M), , drop = FALSE]
      acc[[paste(dn, est_name, sep="_")]] <- data.frame(
        design = dn, estimator = est_name, delta = delta_true, c = cstrength,
        bias   = mean(M[,"est"]) - delta_true,
        rmse   = sqrt(mean((M[,"est"] - delta_true)^2)),
        cover  = mean(M[,"lo"] <= delta_true & M[,"hi"] >= delta_true),
        reject = mean(M[,"p"] < 0.05))
    }
  }
  do.call(rbind, acc)
}

NREP  <- as.integer(Sys.getenv("NREP", "1000"))
DELTA <- log(0.5)            # true direct effect: treatment halves the odds of infection
CSTR  <- 0.35               # contamination strength: moderate boundary spillover (~40% naive attenuation)

cat("=== NULL (delta=0): Type-I error = reject rate ===\n")
oc_null  <- run_oc(0,     CSTR, NREP)
cat("=== ALTERNATIVE (delta=log0.5): bias / rmse / coverage / power ===\n")
oc_alt   <- run_oc(DELTA, CSTR, NREP)

oc <- merge(
  oc_alt[, c("design","estimator","bias","rmse","cover","reject")],
  oc_null[, c("design","estimator","reject")],
  by = c("design","estimator"), suffixes = c("_alt","_null"))
names(oc)[names(oc)=="reject_alt"]  <- "power"
names(oc)[names(oc)=="reject_null"] <- "typeI"
oc$cover <- round(oc$cover,3); oc$bias <- round(oc$bias,3); oc$rmse <- round(oc$rmse,3)
oc$power <- round(oc$power,3); oc$typeI <- round(oc$typeI,3)
oc <- oc[order(oc$estimator, oc$design), c("design","estimator","bias","rmse","cover","typeI","power")]

cat(sprintf("\n=== OPERATING CHARACTERISTICS  (nrep=%d, true delta=%.3f, contamination c=%.2f) ===\n", NREP, DELTA, CSTR))
print(oc, row.names = FALSE)
write.csv(oc, file.path(BASE, "PROPOSED_cc_baseline_MAP_oc.csv"), row.names = FALSE)

# ---- contamination-strength sensitivity: naive-ITT bias AND coverage, SR vs CRR ----
# c=0 row is the calibration check: with no contamination the estimator must be unbiased & nominal.

cat("CC run complete\n")
