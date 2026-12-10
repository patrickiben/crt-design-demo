#!/usr/bin/env Rscript
# ============================================================================
# Public-data edition. Producer for quantities the manuscript quotes in its text that no other deposited script
# writes to a file (referee finding G5-repro-05, 2026-10-18). Each row of PROPOSED_text_claims_MAP.csv is one
# quoted quantity: the value recomputed here, the value the manuscript states, and the source line it supports.
#   haversine accuracy (Methods, distance architecture)        : 57 frozen sites, R = 6371 km vs WGS 84 geodesic
#   inter-metric correlation summary (metric-weighting section) : the 331 deduplicated candidates
#   Population Balance composition for the selected design      : share of the squared metric by covariate
#   COVID-19 dominant net source and sink                        : directed production-attraction flux, beta = 2
#   CLARA K = 12 admissibility across restart streams            : the engine's restart rule over 20 seeds
#   elite-pool members below the null on some metric (Methods)   : the 40 best of the 331 deduplicated candidates
# Run from the deposit root: CCR_CACHE=data/cache CCR_OUT=<dir> Rscript code/PROPOSED_text_claims_MAP.R
# ============================================================================
suppressWarnings(suppressMessages({ library(stats); library(geosphere); library(cluster) }))
CACHE <- Sys.getenv("CCR_CACHE", "cache"); OUT <- Sys.getenv("CCR_OUT", "."); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
rows <- list(); add <- function(id, quantity, value, stated, note = "") rows[[length(rows) + 1]] <<- data.frame(
  claim_id = id, quantity = quantity, value = as.character(value), stated_in_manuscript = as.character(stated), note = note)

# ---- 1. haversine (R = 6371 km) against the WGS 84 geodesic on the 57 frozen sites ----
s <- read.csv(Sys.getenv("CCR_FROZEN_SITES", "data/map_uganda_sites_frozen_20260905.csv"))
hav <- function(la1, lo1, la2, lo2) { R <- 6371; t <- pi/180; dp <- (la2-la1)*t; dl <- (lo2-lo1)*t
  a <- sin(dp/2)^2 + cos(la1*t)*cos(la2*t)*sin(dl/2)^2; 2*R*asin(pmin(1, sqrt(a))) }
pr <- t(combn(nrow(s), 2))
h <- hav(s$lat[pr[,1]], s$lon[pr[,1]], s$lat[pr[,2]], s$lon[pr[,2]])
g <- distGeo(cbind(s$lon[pr[,1]], s$lat[pr[,1]]), cbind(s$lon[pr[,2]], s$lat[pr[,2]])) / 1000
rel <- abs(h - g) / g; small <- g < 10
add("hav_rel", "max relative haversine error vs WGS 84 geodesic, all site pairs (%)", round(100*max(rel), 3), "within 0.6%", sprintf("%d pairs", length(g)))
add("hav_abs10", "max absolute haversine error, pairs closer than 10 km (km)", round(max(abs(h - g)[small]), 4), "within 0.05 km", sprintf("%d pairs under 10 km", sum(small)))

# ---- 2. inter-metric correlation summary over the deduplicated candidates ----
rf_full <- readRDS(file.path(CACHE, "ds_results.rds"))
o_ <- order(-rf_full$composite_score); rf <- rf_full[o_, , drop = FALSE][!duplicated(rf_full$scheme_sig[o_]), , drop = FALSE]
d_cols <- paste0("d_", c("balance","wasser","euler","persistence_gap","vfe","density_symmetry","contam_auc","spatial_mixing","frontier_auc_exposure","mobility_auc_leakage"))
for (nm in c("deduplicated_331", "all_344")) {
  X <- as.matrix((if (nm == "all_344") rf_full else rf)[, d_cols]); R <- cor(X); off <- R[upper.tri(R)]
  ij <- which(abs(R) == max(abs(off)) & upper.tri(R), arr.ind = TRUE)[1, ]
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  add(paste0("cor_mean_", nm), sprintf("mean absolute Pearson correlation of the ten metrics, %s candidates", nrow(X)), round(mean(abs(off)), 3), "0.16")
  add(paste0("cor_max_", nm), sprintf("largest |r| pair, %s candidates", nrow(X)), sprintf("%s & %s, r = %.3f", d_cols[ij[1]], d_cols[ij[2]], R[ij[1], ij[2]]),
      "Population Balance and the Wasserstein distance, r = 0.82")
  add(paste0("pr_", nm), sprintf("participation ratio (sum lambda)^2 / sum lambda^2 of the correlation spectrum, %s candidates", nrow(X)),
      round(sum(ev)^2 / sum(ev^2), 2), "approximately 7.0 of 10")
}

# ---- 3. Population Balance composition for the selected design (engine definition, design-selection lines 105-123) ----
gd <- readRDS(file.path(CACHE, "ds_foundation.rds"))$gd; n <- nrow(gd)
gd$water_prox <- 1 - (rank(gd$elevation) - 1)/(n - 1); gd$log_hh <- log(gd$hhDensity)
bc <- c("mrate_5", "elevation", "log_hh", "water_prox")
covD <- as.matrix(gd[, bc]); Dn <- apply(covD, 2, function(x) { r <- diff(range(x)); if (r == 0) rep(0.5, length(x)) else (x - min(x))/r })
sigma <- apply(Dn, 2, sd); Rc <- cor(Dn); Rc[is.na(Rc)] <- 0
critic <- sigma * apply(Rc, 2, function(c) sum(1 - c)); critic <- critic/sum(critic)
p <- sweep(Dn, 2, colSums(Dn) + 1e-9, "/"); ent <- -apply(p*log(p + 1e-12), 2, sum)/log(nrow(Dn)); entw <- (1 - ent)/sum(1 - ent)
# the bootstrap rank-stability leg is identical for every column (mean rank of n values is (n+1)/2), so it is a
# constant 1/4 here; the engine still fuses all three legs at exponent 1/3
stabw <- rep(1/length(bc), length(bc))
wbal <- exp((log(pmax(critic, 1e-6)) + log(pmax(entw, 1e-6)) + log(pmax(stabw, 1e-6)))/3); wbal <- wbal/sum(wbal); names(wbal) <- bc
sel <- which.max(rf_full$composite_score); tr <- as.integer(strsplit(rf_full$scheme_sig[sel], "_")[[1]])
arm <- seq_len(n) %in% tr
comp <- sapply(bc, function(v) unname(wbal[v]) * (mean(gd[[v]][arm]) - mean(gd[[v]][!arm]))^2)
stopifnot(abs(sqrt(sum(comp)) - rf_full$balance[sel]) < 1e-6 * max(1, rf_full$balance[sel]))   # must reproduce the engine's raw metric
for (v in bc) add(paste0("popbal_share_", v), sprintf("share of the selected design's squared Population Balance from %s (%s K=%d)", v, rf_full$method[sel], rf_full$k_value[sel]),
                  round(comp[[v]]/sum(comp), 4), if (v == "elevation") "dominated by elevation" else "")
smd <- (mean(qlogis(gd$mrate_5[arm]/100)) - mean(qlogis(gd$mrate_5[!arm]/100)))
add("arm_baseline_logit_diff", "selected design: treated minus control mean baseline log-odds", round(smd, 3), "")

# ---- 4. COVID-19 dominant net source and sink (PROPOSED_covid_directional.R lines 18-34, 50) ----
cv <- read.csv(Sys.getenv("CCR_COVID_CSV", "data/covid_louisiana_parishes.csv"), stringsAsFactors = FALSE)
cv <- cv[is.finite(cv$pop) & cv$pop > 0 & is.finite(cv$p0) & cv$p0 > 0 & cv$p0 < 1, ]; m <- nrow(cv)
Dc <- matrix(0, m, m); for (i in 1:m) for (j in 1:m) if (i != j) Dc[i, j] <- hav(cv$lat[i], cv$lon[i], cv$lat[j], cv$lon[j])
Dcf <- pmax(Dc, 5); diag(Dcf) <- Inf
K <- outer(cv$p0*cv$pop, cv$pop*(1 - cv$p0))/(Dcf^2); diag(K) <- 0
NET <- rowSums(K) - colSums(K)
add("covid_net_source", "parish with the largest net directional flux", cv$parish[which.max(NET)], "Orleans")
add("covid_net_sink", "parish with the smallest net directional flux", cv$parish[which.min(NET)], "St. Tammany")

# ---- 5. CLARA K = 12 admissibility across restart streams (PROPOSED_admissibility_check_MAP.R rule) ----
feat <- scale(as.matrix(gd[, c("village_long", "village_lat")]))
strat1 <- which(gd$county == 1L); strat3 <- which(gd$county == 3L)
try_clara <- function(m) { for (att in 1:80) { jit <- if (att == 1) 0 else 0.03
  X1 <- feat[strat1, , drop = FALSE]; X3 <- feat[strat3, , drop = FALSE]
  if (jit > 0) { X1 <- X1 + matrix(rnorm(length(X1), 0, jit), nrow(X1)); X3 <- X3 + matrix(rnorm(length(X3), 0, jit), nrow(X3)) }
  c1 <- pam(X1, m)$clustering; c3 <- pam(X3, m)$clustering
  if (length(unique(c1)) == m && length(unique(c3)) == m && min(table(c1)) >= 2 && min(table(c3)) >= 2) return(att) }
  NA_integer_ }
seeds <- c(20260614, 1:19)
att <- vapply(seeds, function(sd) { set.seed(sd); try_clara(6) }, integer(1))
add("clara_k12_seed_20260614", "CLARA K=12: attempt that first reaches an admissible partition, deposited seed 20260614", ifelse(is.na(att[1]), "none in 80", att[1]), "none within its 80 attempts")
add("clara_k12_streams", "CLARA K=12: restart streams (of 20 seeds) that reach an admissible partition within 80 attempts", sum(!is.na(att)), "admissible within 80 attempts on 3 of 20 independent restart streams",
    paste0("attempts: ", paste(ifelse(is.na(att), "none", att), collapse = ",")))

# ---- 6. elite pool: how many of the 40 allocations a trial draws from fall below the null mean on some metric ----
Zel <- as.matrix(rf[seq_len(40), d_cols])
add("elite_any_below_null", "elite-pool allocations (of 40) with a negative standardized gain Z on at least one of the ten metrics",
    sum(apply(Zel < 0, 1, any)), "37 of that pool's 40")
add("elite_min_z", "most negative standardized gain Z in the elite pool, and its metric",
    sprintf("%.3f (%s)", min(Zel), d_cols[which(Zel == min(Zel), arr.ind = TRUE)[1, 2]]), "by up to 1.36 null standard deviations")

out <- do.call(rbind, rows)
write.csv(out, file.path(OUT, "PROPOSED_text_claims_MAP.csv"), row.names = FALSE)
print(out[, c("claim_id", "value", "stated_in_manuscript")], row.names = FALSE)
cat("wrote PROPOSED_text_claims_MAP.csv\n")
