#!/usr/bin/env Rscript
# 2026-12-02. The mass check (mass_check_ancova/mass_check_ancova.R, part 2) gave the cluster ANCOVA rows with the arm labels
# as drawn. The composite pool (FULL) has tilted arm labels (armswap_check.R). This recomputes the three cluster rows with a
# fair arm-label coin (the mean over a and 1 - a) under the same 22 mass versions: the examined counts, equal masses, and the
# same 20 shuffles. Predictions: out/CLAIMS_TO_TEST_mass_before_run.txt. eta_of, cluster_ancova, mk, map, and the seed and
# order of the shuffle draws are copied verbatim from mass_check_ancova.R. Run from the reframe folder with PKG set.
# No simulation; nothing is downloaded; the package is only read.
options(width = 200); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = tempdir())
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
src <- function(file, lines) { e <- new.env(); eval(parse(text = readLines(file)[lines]), e); e }
S <- src("step2/icc_site_step2.R", 12:54)
C <- src("step2/icc_objectives_step2.R", 19:83)

cc <- 0.35; delta <- log(0.5)
eta_of <- function(E, a) { l0 <- qlogis(E$v$p0); eta0 <- l0 + delta * a
  X <- E$G * outer(a, a, function(x, y) as.numeric(x != y)); Ex <- rowSums(X); s <- 1 - exp(-Ex / E$kappa)
  eb <- ifelse(Ex > 0, (X %*% eta0)[, 1] / Ex, eta0); list(eta = (1 - cc * s) * eta0 + cc * s * eb, s = s) }
cluster_ancova <- function(E, a, cl) { o <- eta_of(E, a)
  d <- data.frame(el = o$eta, arm = a, strat = factor(E$v$strat), p0 = qlogis(E$v$p0), cl = factor(cl))
  both <- all(tapply(d$arm, d$strat, function(x) length(unique(x))) == 2)
  stopifnot(all(tapply(as.integer(d$strat), d$cl, function(x) length(unique(x))) == 1))   # each cluster in one stratum
  cd <- data.frame(el = tapply(d$el, d$cl, mean), arm = tapply(d$arm, d$cl, function(x) x[1]),
                   p0 = tapply(d$p0, d$cl, mean), strat = factor(tapply(as.integer(d$strat), d$cl, function(x) x[1])))
  stopifnot(sum(cd$arm == 1) >= 2, sum(cd$arm == 0) >= 2)
  fa <- lm(reformulate(c("arm", if (both && nlevels(cd$strat) >= 2) "strat", "p0"), response = "el"), data = cd)
  stopifnot(df.residual(fa) >= 1, !is.na(coef(fa)["arm"]))
  unname(coef(fa)["arm"]) - delta }
mk <- function(E, dens) { G <- outer(dens, dens) / (E$Dfloor^2); diag(G) <- 0; list(v = E$v, G = G, kappa = 0.5 * rowSums(G)) }
map <- match(paste(C$v$lat, C$v$lon), paste(S$v$lat, S$v$lon)); stopifnot(!anyNA(map))

# The same random draws as mass_check_ancova.R: set.seed(2), the 500 SR allocations, then one sample(S$v$dens) per shuffle
# (nothing between them draws random numbers).
set.seed(2); sr500 <- sample(S$SR_pool, 500)
versions <- c(list(examined_counts = S$v$dens, equal_masses = rep(1, S$n)),
              setNames(lapply(1:20, function(i) sample(S$v$dens)), paste0("shuffle_", 1:20)))

pools <- c(anc_clusters_all = "SR-cluster", anc_clusters_K8 = "SR-K8", anc_clusters_FULL = "FULL")
t0 <- Sys.time()
res <- do.call(rbind, lapply(names(versions), function(vn) { Ec <- mk(C, versions[[vn]][map])
  r <- do.call(cbind, lapply(names(pools), function(k) { idx <- C$pools[[pools[[k]]]]
    drawn <- vapply(idx, function(j) cluster_ancova(Ec, C$A_ds[, j], C$CL[, j]), 0)
    flipped <- vapply(idx, function(j) cluster_ancova(Ec, 1 - C$A_ds[, j], C$CL[, j]), 0)
    m <- matrix(c(mean(drawn), mean((drawn + flipped) / 2)), 1); colnames(m) <- paste0(k, c("_drawn", "_fair")); m }))
  cat(sprintf("  %s done (%.0f s)\n", vn, as.numeric(difftime(Sys.time(), t0, units = "secs")))); flush.console()
  data.frame(version = vn, r) }))

# ---- 1. The drawn values must reproduce the mass check (part2_mass_versions.csv) ----
old <- rd("mass_check_ancova/out/part2_mass_versions.csv"); stopifnot(identical(old$version, res$version))
dif <- max(abs(as.matrix(old[, names(pools)]) - as.matrix(res[, paste0(names(pools), "_drawn")])))
cat(sprintf("\n== 1. Drawn cluster ANCOVA rows against mass_check_ancova/out/part2_mass_versions.csv: largest difference %.2e\n", dif))
stopifnot(dif < 1e-12)

# ---- 2. Fair-coin rows and the summary lines of the mass check, recomputed ----
f3 <- function(x) formatC(x, format = "f", digits = 3); f4 <- function(x) formatC(x, format = "f", digits = 4)
fair <- as.matrix(res[, paste0(names(pools), "_fair")]); drawn <- as.matrix(res[, paste0(names(pools), "_drawn")])
cat("\n== 2. Noise-free cluster ANCOVA bias at c = 0.35, as drawn and with a fair arm-label coin, by mass version\n")
print(data.frame(version = res$version, all_drawn = f4(drawn[, 1]), all_fair = f4(fair[, 1]), K8_drawn = f4(drawn[, 2]), K8_fair = f4(fair[, 2]),
                 FULL_drawn = f4(drawn[, 3]), FULL_fair = f4(fair[, 3]), CRR_rechosen = f4(old$CRR_rechosen)), row.names = FALSE)
ch <- fair - drawn
cat(sprintf("\nfair minus drawn: all %s to %s; K8 %s to %s; FULL %s to %s\n", f4(min(ch[, 1])), f4(max(ch[, 1])),
  f4(min(ch[, 2])), f4(max(ch[, 2])), f4(min(ch[, 3])), f4(max(ch[, 3]))))
cat(sprintf("cluster rows across the 22 mass versions: as drawn %s to %s; fair coin %s to %s\n",
  f3(min(drawn)), f3(max(drawn)), f3(min(fair)), f3(max(fair))))
gap_d <- old$CRR_rechosen - apply(drawn, 1, max); gap_f <- old$CRR_rechosen - apply(fair, 1, max)
cat(sprintf("versions (of 22) in which every cluster row stays below the re-chosen two-criterion site row: as drawn %d (smallest gap %s, in %s); fair coin %d (smallest gap %s, in %s)\n",
  sum(gap_d > 0), f3(min(gap_d)), res$version[which.min(gap_d)], sum(gap_f > 0), f3(min(gap_f)), res$version[which.min(gap_f)]))
cat(sprintf("the same over the 20 shuffles only (as the mass check printed it): as drawn smallest gap %s; fair coin %s\n",
  f3(min(gap_d[3:22])), f3(min(gap_f[3:22]))))
cat(sprintf("versions in which the fair-coin FULL row exceeds the fair-coin uniform-over-331 row: %d of 22\n", sum(fair[, 3] > fair[, 1])))
write.csv(res, "armswap_check/out/mass_versions_fair_coin.csv", row.names = FALSE)

# ---- 3. Range of the unadjusted cluster RMSE across the nine pools and three variance structures (c = 0.35, effect log 0.5),
# as simulated and with the arm-label artifact subtracted from the bias (the variance is the simulated one), as in section 6
# of armswap_check.R. Results quotes this range against the RMSE of the cluster analysis with the most exposed sites excluded. ----
cat("\n== 3. Unadjusted cluster RMSE across the nine pools and three variance structures, as simulated and corrected\n")
art <- with(rd("armswap_check/out/pools_complement_tilt_noisefree.csv"), setNames(nf_null_drawn, pool))
cfiles <- list(none = "step4/out/step4_cluster_site_ladder_rangenone_nrep1500.csv",
               k10 = "step4/out/step4_cluster_spatial_spatial_range10_nrep1500.csv", k50 = "step4/out/step4_cluster_spatial_spatial_range50_nrep1500.csv")
rm <- do.call(rbind, lapply(names(cfiles), function(s) { d <- rd(cfiles[[s]])
  d35 <- d[d$estimator == "naive" & abs(d$delta - log(0.5)) < 1e-3 & abs(d$c - 0.35) < 1e-9 & d$pool %in% names(art), ]
  stopifnot(nrow(d35) == 9)
  data.frame(structure = s, pool = d35$pool, rmse = d35$rmse_anc, rmse_corrected = sqrt(d35$rmse_anc^2 - d35$bias_anc^2 + (d35$bias_anc - art[d35$pool])^2)) }))
print(data.frame(rm[1:2], rmse = f4(rm$rmse), rmse_corrected = f4(rm$rmse_corrected)), row.names = FALSE)
cat(sprintf("unadjusted cluster RMSE: simulated %s to %s (lowest %s, %s); corrected %s to %s (lowest %s, %s)\n",
  f4(min(rm$rmse)), f4(max(rm$rmse)), rm$pool[which.min(rm$rmse)], rm$structure[which.min(rm$rmse)],
  f4(min(rm$rmse_corrected)), f4(max(rm$rmse_corrected)), rm$pool[which.min(rm$rmse_corrected)], rm$structure[which.min(rm$rmse_corrected)]))
