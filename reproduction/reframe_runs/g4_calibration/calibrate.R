# G4. Fixed-pool sharp-null tests and paired operating-characteristic comparisons.  Usage: Rscript
# --vanilla calibrate.R PACKAGE OUTPUT NREP [benchmark|full]
args <- commandArgs(TRUE)
stopifnot(length(args) >= 3)
P <- normalizePath(args[1])
out <- args[2]
B <- as.integer(args[3])
stopifnot(B >= 8)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
mode <- if (length(args) > 3) args[4] else "full"
Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = tempdir(), CCR_CELLS = "all", CCR_VARSTRUCT = "site",
  CCR_RANGE_KM = "50")
read_pre <- function(path, stop_at) {
  path <- file.path(P, "reframe_runs", path)
  txt <- readLines(path)
  cut <- which(startsWith(txt, stop_at))
  stopifnot(length(cut) == 1)
  env <- new.env(parent = globalenv())
  invisible(capture.output(eval(parse(text = txt[seq_len(cut - 1L)]), env)))
  env
}
C <- read_pre("step4/icc_objectives_step4.R", "estimate3 <- function")
S <- read_pre("step2/icc_site_step2.R", "estimate2 <- function")
stopifnot(all.equal(C$v$p0, S$v$p0, check.attributes = FALSE) == TRUE, all(C$v$N == S$v$N), all(C$D ==
  S$D))
S$VS <- "iid"
C$VS <- "site"
n <- nrow(C$v)
tau <- sqrt(0.05 * (pi^2/3)/0.95)
# The slope is linear in the 57 empirical logits. Precompute the coefficient vector for each joint
# partition/allocation.
make_fit <- function(a, cl, v) {
  lab <- factor(cl)
  Q <- t(model.matrix(~lab - 1))
  Q <- Q/rowSums(Q)
  za <- drop(Q %*% a)
  stopifnot(max(abs(za - round(za))) < 1e-12)
  z <- round(za)
  X0 <- cbind(1, round(drop(Q %*% as.integer(factor(v$strat)))), drop(Q %*% qlogis(v$p0)))
  q0 <- qr(X0)
  rz <- qr.resid(q0, z)
  d <- sum(rz^2)
  stopifnot(d > 1e-08, all(z %in% c(0, 1)))
  X <- cbind(X0, z)
  qr1 <- qr(X)
  stopifnot(qr1$rank == 4)
  list(Q = Q, X0 = X0, z = z, qr0 = q0, qr1 = qr1, rz = rz, slope = drop(crossprod(Q, rz/d)), den = d,
    K = nrow(Q))
}
site_fold <- seq_len(n)
sp <- list(SR = S$SR_pool, CR = S$CR_pool, CRR = S$CRR_pool)
common <- cbind(1, as.integer(factor(S$v$strat)), qlogis(S$v$p0))
site_rz <- qr.resid(qr(common), S$A)
site_slopes <- sweep(site_rz, 2L, colSums(site_rz^2), "/")
cluster_fits <- lapply(seq_len(ncol(C$A_ds)), function(j) make_fit(C$A_ds[, j], C$CL[, j], C$v))
cs <- do.call(cbind, lapply(cluster_fits, "[[", "slope"))
get_pool <- function(pool) {
  site <- pool %in% names(sp)
  i <- if (site)
    sp[[pool]] else C$pools[[pool]]
  A <- if (site)
    S$A[, i, drop = FALSE] else C$A_ds[, i, drop = FALSE]
  w <- rep(1/length(i), length(i))
  parts <- if (site)
    rep("site", length(i)) else C$part[i]
  if (pool == "SR-FULLmix")
    w <- as.numeric(C$mix[parts])/sum(C$mix)/as.numeric(table(parts)[parts])
  stopifnot(abs(sum(w) - 1) < 1e-10, all(w > 0))
  list(site = site, i = i, A = A, w = w, parts = parts, slopes = if (site) site_slopes[, i, drop = FALSE] else cs[,
    i, drop = FALSE])
}
key <- function(a) paste(as.integer(a), collapse = "")
all_pools <- lapply(setNames(c(names(sp), names(C$pools)), c(names(sp), names(C$pools))), get_pool)
# Exact ties include arm-swapped coefficients equal up to machine rounding.
rand_p <- function(values, obs, w) min(1, sum(w[abs(values) >= abs(obs) - 1e-12 * max(1, abs(obs))])/sum(w))
decisions <- function(p) p <= 0.05 + 1e-12
fixed_field <- sin(seq_len(n) * sqrt(2)) + cos(seq_len(n) * sqrt(5))/20
support <- do.call(rbind, lapply(names(all_pools), function(name) {
  t <- all_pools[[name]]
  ids <- apply(t$A, 2, key)
  rev <- match(apply(1 - t$A, 2, key), ids)
  vals <- drop(crossprod(t$slopes, fixed_field))
  w <- t$w
  # Evaluate all possible realised assignments for this same fixed set of outcomes, including
  # asymmetric/weighted pools.
  ps <- vapply(vals, function(v) rand_p(vals, v, w), 0)
  stopifnot(abs(sum(w) - 1) < 1e-10, sum(w[decisions(ps)]) <= 0.05 + 1e-12, length(unique(ids)) ==
    length(ids))
  data.frame(design = name, assignments = length(w), partitions = length(unique(t$parts)), complemented = sum(!is.na(rev)),
    mass_min = min(w), mass_max = max(w), min_p_on_fixed_field = min(ps), size_on_fixed_field = sum(w[decisions(ps)]),
    all_tied_p = rand_p(rep(0, length(w)), 0, w))
}))
write.csv(support, file.path(out, "support.csv"), row.names = FALSE)
# Conditional support within each actual partition for a study that chooses to condition on
# partition.
cond <- do.call(rbind, lapply(names(C$pools), function(name) {
  t <- all_pools[[name]]
  do.call(rbind, lapply(unique(t$parts), function(p) {
    ix <- which(t$parts == p)
    w <- t$w[ix]/sum(t$w[ix])
    a <- t$A[, ix, drop = FALSE]
    values <- drop(crossprod(t$slopes[, ix, drop = FALSE], fixed_field))
    ps <- vapply(values, function(v) rand_p(values, v, w), 0)
    data.frame(design = name, partition = p, probability = sum(t$w[ix]), orientations = length(ix),
      complements = sum(apply(1 - a, 2, key) %in% apply(a, 2, key)), min_p_on_fixed_field = min(ps),
      size_on_fixed_field = sum(w[decisions(ps)]))
  }))
}))
write.csv(cond, file.path(out, "partition_support.csv"), row.names = FALSE)
# Realized-ANCOVA, tested model weights against lm; wild bootstrap under the restricted null only
# for independent units.
model <- function(fit, el) {
  u <- drop(fit$Q %*% el)
  est <- sum(fit$slope * el)
  s2 <- sum(qr.resid(fit$qr1, u)^2)/(fit$K - 4)
  t <- est/sqrt(s2/fit$den)
  c(estimate = est, t = t, p = 2 * pt(-abs(t), fit$K - 4))
}
wild <- function(fit, el, signs, observed_t) {
  # Rademacher sign-flip null bootstrap, HC2 restricted-residual scaling. Signed residuals are not
  # an exact finite-sample law.
  u <- drop(fit$Q %*% el)
  h0 <- rowSums(qr.Q(fit$qr0)^2)
  r <- qr.resid(fit$qr0, u)/sqrt(1 - h0)
  sim <- signs * r
  tb <- drop(crossprod(fit$rz, sim))/sqrt(fit$den * colSums(qr.resid(fit$qr1, sim)^2)/(fit$K - 4))
  ext <- sum(abs(tb) >= abs(observed_t) - 1e-12)
  if (fit$K == 8)
    ext/ncol(signs) else (1 + ext)/(1 + ncol(signs))
}
all_signs <- t(as.matrix(expand.grid(rep(list(c(-1, 1)), 8))))
stopifnot(ncol(all_signs) == 256)
# The bootstrap sign stream is independent of the outcome/assignment RNG.
bench <- mode == "benchmark"
base_grid <- expand.grid(design = c("FULL", "SR-K8", "SR-cluster"), delta = c(0, log(0.5)), cc = 0, stringsAsFactors = FALSE)
grid <- rbind(transform(base_grid, structure = "independent"), transform(base_grid[1:3, ], cc = 0.35,
  delta = log(0.5), structure = "independent"), transform(base_grid[1:3, ], structure = "50km"))
grid$seed <- 660000 + seq_len(nrow(grid))
grid$historical <- TRUE
extra <- expand.grid(design = c("CRR", "SR", "SR-Spec8", "SR-FULLmix"), delta = c(0, log(0.5)), cc = 0,
  structure = "independent", stringsAsFactors = FALSE)
extra <- rbind(extra, transform(extra[extra$delta == 0 & extra$design %in% c("CRR", "SR-Spec8"), ], structure = "50km"))
extra <- rbind(extra, transform(extra[extra$design == "CRR" & extra$delta == 0 & extra$structure == "independent",
  ], cc = 0.35), data.frame(design = "FULL", delta = 0, cc = 0.35, structure = "independent"))
extra$seed <- 771490 + seq_len(nrow(extra))
extra$historical <- FALSE
grid <- rbind(grid, extra)
grid$series <- ifelse(grid$historical, "historical", "new")
repcheck <- subset(grid, structure == "independent" & cc == 0 & delta == 0 & design %in% c("FULL", "SR-cluster",
  "SR-Spec8", "CRR"))
repcheck$seed <- 846005 + seq_len(nrow(repcheck))
repcheck$historical <- FALSE
repcheck$series <- "fresh_repeat"
splitcheck <- subset(repcheck, design %in% c("FULL", "SR-Spec8"))
splitcheck$seed <- 853060 + seq_len(nrow(splitcheck))
splitcheck$series <- "split_check"
splitcheck$structure <- "split"
grid <- rbind(grid, repcheck, splitcheck)
# Benchmark the widest site pool, fixed low-K partition, weighted mixture, and an exact historic
# seed.
if (bench) grid <- grid[match(c("SR", "SR-Spec8", "SR-FULLmix", "FULL", "CRR"), grid$design), ]
archive <- read.csv(file.path(P, "reframe_runs/check3/neon_df_check.csv"))
precise <- read.csv(file.path(P, "reframe_runs/mc_uncertainty/out/finite_cluster.csv"))
field50 <- t(chol(exp(-C$D/50) + diag(1e-10, n)))
start <- proc.time()
results <- list()
paired <- list()
controls <- list()
for (k in seq_len(nrow(grid))) {
  g <- grid[k, ]
  name <- g$design
  pool <- all_pools[[name]]
  site <- pool$site
  env <- if (site)
    S else C
  env$VS <- if (g$structure == "50km")
    "spatial" else if (g$structure == "split")
    "split" else if (site)
    "iid" else "site"
  env$CHOL <- field50
  set.seed(g$seed)
  row <- matrix(NA_real_, B, 9, dimnames = list(NULL, c("assignment", "estimate", "t_model", "p_model",
    "p_randomization", "p_within_partition", "p_wild", "p_randomization_t", "p_within_partition_t")))
  els <- matrix(NA_real_, n, B)
  actual <- integer(B)
  for (b in seq_len(B)) {
    j <- if (site)
      pool$i[sample.int(length(pool$i), 1)] else env$draw(name)
    ix <- match(j, pool$i)
    a <- pool$A[, ix]
    y <- if (site)
      env$simulate_outcomes(a, g$delta, g$cc, tau)$y else env$simulate_outcomes(a, env$CL[, j], g$delta, g$cc, tau)$y
    el <- log((y + 0.5)/(env$v$N - y + 0.5))
    f <- if (site)
      NULL else cluster_fits[[j]]
    if (site) {
      rz <- site_rz[, j]
      den <- sum(rz^2)
      z <- sum(site_slopes[, j] * el)
      e <- qr.resid(qr(common), el) - rz * z
      tt <- z/sqrt(sum(e^2)/(n - 4)/den)
      m <- c(estimate = z, t = tt, p = 2 * pt(-abs(tt), n - 4))
    } else m <- model(f, el)
    row[b, 1:4] <- c(j, m)
    els[, b] <- el
    actual[b] <- ix
    if (b <= 3) {
      if (site)
        f <- make_fit(a, site_fold, env$v)
      u <- drop(f$Q %*% el)
      lmfit <- lm.fit(cbind(f$X0, f$z), u)
      testref <- summary(lm(u ~ f$z + f$X0[, -1]))$coefficients[2, ]
      stopifnot(abs(testref[1] - m[1]) < 1e-09, abs(testref[4] - m[3]) < 1e-09)
    }
    if ((name == "SR-Spec8" || name == "CRR") && g$structure == "independent") {
      if (site) {
        f <- make_fit(a, site_fold, env$v)
        rng <- .Random.seed
        set.seed(48517 + b + 17000 * k)
        signs <- matrix(sample(c(-1, 1), n * 999, replace = TRUE), n, 999)
        .Random.seed <- rng
      } else signs <- all_signs
      row[b, 7] <- wild(f, el, signs, m["t"])
    }
  }
  # Batch matrix multiplication limits memory and permits the full 6000-orientation site pool.
  for (b0 in seq.int(1, B, by = 96)) {
    block <- b0:min(B, b0 + 95)
    vals <- crossprod(pool$slopes, els[, block, drop = FALSE])
    student <- matrix(NA_real_, nrow(vals), ncol(vals))
    Y <- els[, block, drop = FALSE]
    for (partition in unique(pool$parts)) {
      jj <- which(pool$parts == partition)
      ix <- pool$i[jj]
      if (site) {
        base_ss <- colSums(qr.resid(qr(common), Y)^2)
        den <- colSums(site_rz[, ix, drop = FALSE]^2)
        df <- n - 4
      } else {
        f <- cluster_fits[[ix[1]]]
        base_ss <- colSums(qr.resid(f$qr0, f$Q %*% Y)^2)
        den <- vapply(cluster_fits[ix], "[[", 0, "den")
        df <- f$K - 4
      }
      sse <- matrix(base_ss, length(ix), length(block), byrow = TRUE) - vals[jj, , drop = FALSE]^2 *
        den
      stopifnot(min(sse) > 0)
      student[jj, ] <- vals[jj, , drop = FALSE] * sqrt(den * df/sse)
    }
    for (jj in seq_along(block)) {
      b <- block[jj]
      ix <- actual[b]
      z <- vals[, jj]
      tstat <- student[, jj]
      stopifnot(abs(z[ix] - row[b, 2]) < 1e-09, abs(tstat[ix] - row[b, 3]) < 1e-08)
      row[b, 5] <- rand_p(z, z[ix], pool$w)
      same <- pool$parts == pool$parts[ix]
      wcond <- pool$w[same]/sum(pool$w[same])
      row[b, 6] <- rand_p(z[same], z[ix], wcond)
      row[b, 8] <- rand_p(tstat, tstat[ix], pool$w)
      row[b, 9] <- rand_p(tstat[same], tstat[ix], wcond)
    }
  }
  label <- paste(name, g$structure, if (g$delta == 0)
    "null" else "benefit", g$cc, g$series, sep = "_")
  if (!bench) {
    con <- gzfile(file.path(out, paste0(label, ".csv.gz")), "wt")
    write.csv(as.data.frame(row), con, row.names = FALSE)
    close(con)
  }
  mcols <- c(model = 4, randomization = 5, condition_partition = 6, wild_bootstrap = 7, randomization_t = 8,
    condition_partition_t = 9)
  valid <- mcols[colSums(is.finite(row[, mcols, drop = FALSE])) == B]
  stopifnot(all(is.finite(row[, 1:6])))
  if (g$structure == "split" && length(unique(pool$parts)) > 1)
    valid <- valid[!names(valid) %in% c("randomization", "randomization_t")]
  ymc <- lapply(valid, function(i) decisions(row[, i]))
  tab <- do.call(rbind, lapply(names(valid), function(method) {
    z <- ymc[[method]]
    pr <- mean(z)
    data.frame(g, method = method, n = B, rejected = sum(z), rate = pr, rejected_strict = sum(row[,
      valid[method]] < 0.05 - 1e-12), at_005 = sum(abs(row[, valid[method]] - 0.05) <= 1e-12),
      ci_lower = if (sum(z) == 0)
        0 else qbeta(0.025, sum(z), B - sum(z) + 1), ci_upper = if (sum(z) == B)
        1 else qbeta(0.975, sum(z) + 1, B - sum(z)), mcse = sqrt(pr * (1 - pr)/B), bias = mean(row[,
        2]) - g$delta, mcse_bias = sd(row[, 2])/sqrt(B), p_min = min(row[, valid[method]]))
  }))
  results[[k]] <- tab
  if (g$historical && !bench && B == 4000) {
    ref <- subset(archive, structure == g$structure & pool == name & abs(delta - g$delta) < 1e-04 &
      abs(c - g$cc) < 1e-10 & estimator == "d_cluster_ANCOVA")
    fullref <- subset(precise, structure == g$structure & design == name & abs(delta - g$delta) <
      1e-08 & abs(c - g$cc) < 1e-10 & analysis == "d_cluster_ANCOVA")
    stopifnot(nrow(fullref) == 1, abs(mean(row[, 2]) - g$delta - fullref$bias) < 1e-12, sum(row[,
      4] < 0.05) == round(fullref$rejection * B))
    stopifnot(nrow(ref) == 1, abs(round(mean(row[, 2]) - g$delta, 4) - ref$bias) < 1e-10, abs(round(mean(row[,
      4] < 0.05), 4) - ref$reject) < 1e-10)
    controls[[length(controls) + 1]] <- data.frame(label, actual_model_n = sum(row[, 4] < 0.05),
      reference_rate = ref$reject, reference_bias = ref$bias)
  }
  # A paired bootstrap resamples whole trials, keeping each within-trial comparison intact. A
  # multinomial draw of the -1/0/+1 difference counts is algebraically identical to index
  # resampling.
  set.seed(33384 + k)
  for (m in setdiff(names(valid), "model")) {
    d <- as.integer(ymc[[m]]) - as.integer(ymc$model)
    ncat <- tabulate(d + 2, nbins = 3)
    cd <- rmultinom(4999, B, ncat/B)
    q <- quantile((cd[3, ] - cd[1, ])/B, c(0.025, 0.975), names = FALSE, type = 1)
    paired[[length(paired) + 1]] <- data.frame(g, method = m, n = B, increment = sum(d == 1), decrement = sum(d ==
      -1), rate_difference = mean(d), mcse_paired = sd(d)/sqrt(B), lower = q[1], upper = q[2])
  }
  cat(label, "n", B, "model", sum(ymc$model), "exact", if (is.null(ymc$randomization))
    NA else sum(ymc$randomization), "elapsed", round((proc.time() - start)[3], 2), "s\n")
  flush.console()
}
write.csv(do.call(rbind, results), file.path(out, "calibration.csv"), row.names = FALSE)
write.csv(do.call(rbind, paired), file.path(out, "paired_comparisons.csv"), row.names = FALSE)
if (length(controls)) write.csv(do.call(rbind, controls), file.path(out, "matched_historical.csv"), row.names = FALSE)
cat("Complete", format(Sys.time(), tz = "UTC"), "UTC\n")
print(proc.time() - start)
