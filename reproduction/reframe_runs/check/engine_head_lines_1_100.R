#!/usr/bin/env Rscript
# ============================================================================
# Public-data edition (Statistics in Medicine submission archive); runs on public data only.
# Operating-characteristics simulation that answers the central referee gap:
# "does optimizing the contamination-resilient DESIGN actually improve INFERENCE
#  (bias / coverage / size / power) relative to simple and covariate-constrained
#  randomization?" -- the question the manuscript currently never tests.
#
# ESTIMAND (stated formally). Under spatial interference summarized by an exposure mapping (Aronow & Samii 2017; direct effect after Hudgens & Halloran 2008;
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
# 2026-09-05 (harness G2/G4): the analysis filter is applied BEFORE the latitude median is taken, so the
# two bands are the 28/29 split the manuscript and the design-selection engine both report. Previously the
# median came from the 110 unfiltered rows and the analysed 57 sites fell 5/52, which no text described.
v$strat <- as.integer(v$lat >= median(v$lat)) + 1L   # 2 latitude bands (derived, NOT sub-counties)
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
CRR_pool <- order(comb_rank)[1:40]                         # elite pool of 40 (matches manuscript's pool)
