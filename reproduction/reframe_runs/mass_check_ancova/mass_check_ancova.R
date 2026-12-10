#!/usr/bin/env Rscript
# Mass check with cluster ANCOVA, 2026-12-02. Patrick: "rerun the quick noise-free equal-mass and 20-shuffle check using
# cluster ANCOVA so it matches the primary estimator".
# Copies section M of check2/progress_check.R (setup lines, eta_of, site_ols, two_stage, mk and rung verbatim) and adds
# cluster_ancova, which follows estimate3 in step4/icc_objectives_step4.R. Run from the reframe folder with PKG set.
# No simulation, nothing downloaded, the package is only read.
options(width = 220); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = "mass_check_ancova/out/setup_scratch")
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }

# ---- rebuild designs from the script copies (setup lines only), as in check2/progress_check.R ----
src <- function(file, lines) { e <- new.env(); eval(parse(text = readLines(file)[lines]), e); e }
S <- src("step2/icc_site_step2.R", 12:54)
C <- src("step2/icc_objectives_step2.R", 19:83)

# ---- noise-free bias of each analysis for one allocation (verbatim from check2/progress_check.R) ----
cc <- 0.35; delta <- log(0.5)
eta_of <- function(E, a) { l0 <- qlogis(E$v$p0); eta0 <- l0 + delta * a
  X <- E$G * outer(a, a, function(x, y) as.numeric(x != y)); Ex <- rowSums(X); s <- 1 - exp(-Ex / E$kappa)
  eb <- ifelse(Ex > 0, (X %*% eta0)[, 1] / Ex, eta0); list(eta = (1 - cc * s) * eta0 + cc * s * eb, s = s) }
site_ols <- function(E, a, keep = NULL) { o <- eta_of(E, a); d <- data.frame(el = o$eta, arm = a, strat = factor(E$v$strat), p0 = qlogis(E$v$p0))
  if (!is.null(keep)) d <- d[o$s <= quantile(o$s, 0.70), ]
  coef(lm(el ~ arm + strat + p0, d))["arm"] - delta }
two_stage <- function(E, a, cl, wt = c("equal", "size")) { wt <- match.arg(wt); o <- eta_of(E, a)
  d <- data.frame(el = o$eta, arm = a, strat = factor(E$v$strat), p0 = qlogis(E$v$p0), cl = cl)
  both <- all(tapply(d$arm, d$strat, function(x) length(unique(x))) == 2)
  r <- residuals(lm(if (both) el ~ strat + p0 else el ~ p0, d))
  m <- tapply(r, d$cl, mean); ar <- tapply(d$arm, d$cl, function(x) x[1]); w <- if (wt == "equal") rep(1, length(m)) else as.numeric(table(d$cl))
  weighted.mean(m[ar == 1], w[ar == 1]) - weighted.mean(m[ar == 0], w[ar == 0]) - delta }

# ---- NEW: noise-free cluster ANCOVA, as in estimate3 (step 4): cluster means of the site logit and of the logit
# baseline risk, arm, and the stratum term only when both arms appear in every stratum ----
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

# ---- Part 1: does the noise-free ANCOVA stand in for the simulated ANCOVA? (step 4, no sharing, naive, c = 0.35, log 0.5) ----
cat("== 1. Noise-free cluster ANCOVA at the examined counts against the simulated cluster ANCOVA (step 4, no sharing)\n")
sim_l <- rd("step4/out/step4_cluster_site_ladder_rangenone_nrep1500.csv"); sim_p <- rd("step4/out/step4_cluster_site_panel_rangenone_nrep1500.csv")
pick <- function(d, pn) { r <- d[d$pool == pn & d$estimator == "naive" & abs(d$delta - log(0.5)) < 1e-3 & abs(d$c - 0.35) < 1e-9, ]
  stopifnot(nrow(r) == 1); c(bias_anc = r$bias_anc, bias_cl = r$bias_cl) }
part <- C$part
p1 <- do.call(rbind, lapply(names(C$pools), function(pn) { idx <- C$pools[[pn]]
  w <- if (pn == "SR-FULLmix") { mx <- C$mix; (as.numeric(mx[part[idx]]) / sum(mx)) / as.numeric(table(part[idx])[part[idx]]) } else rep(1 / length(idx), length(idx))
  f <- function(fun) sum(w * vapply(idx, fun, 0)); s <- pick(sim_l, pn)
  data.frame(pool = pn, allocations = length(idx),
    noisefree_two_stage = f(function(j) two_stage(C, C$A_ds[, j], C$CL[, j], "equal")), simulated_two_stage = s[["bias_cl"]],
    noisefree_ancova = f(function(j) cluster_ancova(C, C$A_ds[, j], C$CL[, j])), simulated_ancova = s[["bias_anc"]]) }))
p2 <- do.call(rbind, lapply(sort(unique(part)), function(p) { idx <- which(part == p); s <- pick(sim_p, paste0("P-", gsub(" ", "-", p)))
  data.frame(pool = p, allocations = length(idx),
    noisefree_two_stage = mean(vapply(idx, function(j) two_stage(C, C$A_ds[, j], C$CL[, j], "equal"), 0)), simulated_two_stage = s[["bias_cl"]],
    noisefree_ancova = mean(vapply(idx, function(j) cluster_ancova(C, C$A_ds[, j], C$CL[, j]), 0)), simulated_ancova = s[["bias_anc"]]) }))
p12 <- rbind(p1, p2); p12$diff_two_stage <- p12$noisefree_two_stage - p12$simulated_two_stage; p12$diff_ancova <- p12$noisefree_ancova - p12$simulated_ancova
print(cbind(p12[1:2], round(p12[3:8], 4)), row.names = FALSE)
cat(sprintf("largest |noise-free - simulated|: two-stage %.4f, ANCOVA %.4f (rule: ANCOVA above 0.015 in any pool means not a stand-in)\n",
  max(abs(p12$diff_two_stage)), max(abs(p12$diff_ancova))))
write.csv(p12, "mass_check_ancova/out/part1_noisefree_vs_simulated.csv", row.names = FALSE)

# ---- Part 2: section M, with ANCOVA beside the two-stage rows (same seed, same shuffles) ----
cat("\n== 2. Can the gravity mass change the ladder? Noise-free naive bias at c = 0.35 with the mass replaced (equal masses; the examined counts shuffled among sites, 20 times)\n")
cat("   Site rows: site-level least squares. Cluster rows: two-stage (as in check2, section M) and cluster ANCOVA. Cluster designs are unchanged.\n")
mk <- function(E, dens) { G <- outer(dens, dens) / (E$Dfloor^2); diag(G) <- 0; list(v = E$v, G = G, kappa = 0.5 * rowSums(G)) }
map <- match(paste(C$v$lat, C$v$lon), paste(S$v$lat, S$v$lon)); stopifnot(!anyNA(map))
set.seed(2); sr500 <- sample(S$SR_pool, 500)
rung <- function(dens_S) { Es <- mk(S, dens_S); Ec <- mk(C, dens_S[map])
  flux <- 2 * colSums(S$A * (Es$G %*% (1 - S$A))); crr_new <- order(rank(S$bal_vec) + rank(flux))[1:40]
  sb <- function(idx) mean(vapply(idx, function(j) site_ols(Es, S$A[, j]), 0))
  cb <- function(pn) mean(vapply(C$pools[[pn]], function(j) two_stage(Ec, C$A_ds[, j], C$CL[, j], "equal"), 0))
  ca <- function(pn) mean(vapply(C$pools[[pn]], function(j) cluster_ancova(Ec, C$A_ds[, j], C$CL[, j]), 0))   # NEW
  c(SR = sb(sr500), CRR_deposited_choice = sb(S$CRR_pool), CRR_rechosen = sb(crr_new),
    clusters_all = cb("SR-cluster"), clusters_K8 = cb("SR-K8"), clusters_FULL = cb("FULL"),
    anc_clusters_all = ca("SR-cluster"), anc_clusters_K8 = ca("SR-K8"), anc_clusters_FULL = ca("FULL")) }
base <- rung(S$v$dens); eq <- rung(rep(1, S$n))
sh <- t(vapply(1:20, function(i) rung(sample(S$v$dens)), base))
out <- rbind(examined_counts = base, equal_masses = eq, shuffled_mean = colMeans(sh), shuffled_min = apply(sh, 2, min), shuffled_max = apply(sh, 2, max))
print(round(out, 3))
write.csv(data.frame(version = c("examined_counts", "equal_masses", paste0("shuffle_", 1:20)), rbind(base, eq, sh), row.names = NULL),
  "mass_check_ancova/out/part2_mass_versions.csv", row.names = FALSE)

# reproduction of check2 section M (three decimals, as printed there)
old <- readLines("check2/progress_check_output.txt"); i <- grep("^== M\\.", old)
tab <- read.table(text = old[(i + 2):(i + 7)], header = TRUE, stringsAsFactors = FALSE)
new3 <- round(out[, 1:6], 3); dif <- max(abs(as.matrix(tab) - new3))
cat(sprintf("\nreproduction of check2 section M (site and two-stage columns, three decimals): largest difference %.4f\n", dif))
gap <- function(cols) c(sum(apply(sh[, cols], 1, max) < sh[, 3]), min(sh[, 3] - apply(sh[, cols], 1, max)))
g_ts <- gap(4:6); g_an <- gap(7:9)
cat(sprintf("shuffles in which every cluster row stays below the re-chosen two-criterion site row: two-stage %d of 20 (smallest gap %.3f); ANCOVA %d of 20 (smallest gap %.3f)\n",
  g_ts[1], g_ts[2], g_an[1], g_an[2]))
cat(sprintf("equal masses: re-chosen two-criterion %.3f; largest cluster row two-stage %.3f, ANCOVA %.3f\n", eq[3], max(eq[4:6]), max(eq[7:9])))
cat(sprintf("ANCOVA minus two-stage across the 22 mass versions: %.3f to %.3f\n",
  min(rbind(base, eq, sh)[, 7:9] - rbind(base, eq, sh)[, 4:6]), max(rbind(base, eq, sh)[, 7:9] - rbind(base, eq, sh)[, 4:6])))
cat(sprintf("ANCOVA cluster rows across the 22 mass versions: %.3f to %.3f; re-chosen two-criterion site row %.3f to %.3f; simple randomization %.3f to %.3f\n",
  min(rbind(base, eq, sh)[, 7:9]), max(rbind(base, eq, sh)[, 7:9]), min(rbind(base, eq, sh)[, 3]), max(rbind(base, eq, sh)[, 3]),
  min(rbind(base, eq, sh)[, 1]), max(rbind(base, eq, sh)[, 1])))
