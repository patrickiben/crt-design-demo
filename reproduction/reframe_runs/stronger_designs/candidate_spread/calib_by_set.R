#!/usr/bin/env Rscript
# Frozen finite-pool ordinary t inference and sharp-null randomization checks.
# Usage: Rscript --vanilla calib_by_set.R benchmark|production OUTPUT_DIRECTORY ALLOCATION_TABLE SEED_OFFSET
# Variant of run.R (Claude (Opus 5.5), 7 December 2026): reads the allocation table named on the command line, allows a start or
# search result that occurs twice (two rows at 1/80), adds SEED_OFFSET to the nine seeds, and stops after
# 30 minutes. Otherwise unchanged.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
setTimeLimit(elapsed = 1800)
mode <- match.arg(args[1], c("benchmark", "production"))
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, "../../.."))

# Execute the original published survey cleaning, indexing, great-circle geometry
# and gravity calculation. Do not rebuild the optimized pool from a new seed.
native <- readLines(file.path(root, "reframe_runs/step2/icc_site_step2.R"))
begin <- which(startsWith(native, "pr <- readRDS("))
end <- which(startsWith(native, "# STEP 2 ("))
stopifnot(length(begin) == 1L, length(end) == 1L, begin < end)
data_env <- new.env(parent = globalenv())
data_env$CACHE <- file.path(root, "cache")
eval(parse(text = native[begin:(end - 1L)]), data_env)
v <- data_env$v
n <- nrow(v)
G <- data_env$G
D <- data_env$D
kappa <- data_env$kappa
baseline <- qlogis(v$p0)
sizes <- as.integer(v$N)
paired <- c(8L, 50L, 33L)
stopifnot(n == 57L, sum(sizes) == 13797L, identical(sizes[paired], c(2154L, 2078L, 2800L)))
sizes[paired] <- sizes[paired] / 2L
stopifnot(sum(sizes) == 10281L, all(sizes > 0L))
catalog <- read.csv(args[3],
                    colClasses = c("character", "character", "numeric"))
allocations <- function(design) {
    law <- catalog[catalog$design == design, ]
    A <- vapply(strsplit(law$signature, "", fixed = TRUE), as.integer, integer(n))
    stopifnot(ncol(A) == 80L, all(law$probability == 1/80),
              all(rowMeans(A) == .5), all(chartr("01", "10", law$signature) %in% law$signature))
    A
}
config <- function(a) {
    cross <- G * outer(a, a, "!=")
    ev <- rowSums(cross)
    stopifnot(all(ev > 0))
    sat <- -expm1(-ev/kappa)
    X <- cbind(1, a, as.integer(v$strat == 2L), baseline)
    q <- qr(X)
    Fisher <- chol2inv(chol(crossprod(X)))
    weight <- drop(X %*% Fisher[, 2])
    stopifnot(q$rank == 4L, abs(sum(weight * a) - 1) < 1e-11, abs(sum(weight * baseline)) < 1e-11)
    list(arm = a, projection = q, residual = diag(n) - tcrossprod(qr.Q(q)), weight = weight,
         scaled_var = Fisher[2, 2], exposure = sat, cross_mean = sweep(cross, 1L, ev, "/"))
}
A <- allocations("local_search")
configs <- lapply(seq_len(ncol(A)), function(i) config(A[, i]))
W <- vapply(configs, "[[", numeric(n), "weight")
df <- n - 4L
critical <- qt(.975, df)
tau2 <- .05/.95 * pi^2/3
covariance <- list(independent = diag(n), shared10 = .5 * (diag(n) + exp(-D/10)),
                   shared50 = .5 * (diag(n) + exp(-D/50)))
covariance <- lapply(covariance, function(V) tau2 * V)
latent <- do.call(rbind, lapply(names(covariance), function(model) {
    V <- covariance[[model]]
    true_variance <- vapply(configs, function(x) drop(crossprod(x$weight, V %*% x$weight)), 0.0)
    ordinary <- vapply(configs, function(x) sum(x$residual * V)/df * x$scaled_var, 0.0)
    data.frame(structure = model, orientations = length(configs), df = df,
               mean_latent_true_variance = mean(true_variance),
               mean_latent_ordinary_variance = mean(ordinary), ratio = mean(true_variance)/mean(ordinary))
}))
stopifnot(abs(latent$ratio[1] - 1) < 1e-12)
geometry <- do.call(rbind, lapply(c("raw", "local_search"), function(design) {
    arm <- allocations(design)
    same <- (tcrossprod(2 * arm - 1)/ncol(arm) + 1)/2
    sat <- vapply(seq_len(ncol(arm)), function(i) mean(config(arm[, i])$exposure), 0.0)
    do.call(rbind, lapply(c(5, 10, 25, Inf), function(radius) {
        prob <- same[upper.tri(D) & D <= radius]
        data.frame(design, max_distance_km = radius, pairs = length(prob),
                   mean_prob_same = mean(prob), always_same = sum(prob == 1),
                   at_least_90_pct_same = sum(prob >= .90), mean_saturated_exposure = mean(sat))
    }))
}))
stopifnot(identical(geometry$pairs[geometry$design == "local_search"], c(16L,47L,125L,1596L)))
write.csv(latent, file.path(out, "latent_variance.csv"), row.names = FALSE)
write.csv(geometry, file.path(out, "geometry.csv"), row.names = FALSE)

# Equal-probability full enumeration. The tolerance conservatively includes
# numerically tied coefficients (including reversed orientations).
extreme_counts <- function(el, j) {
    values <- abs(crossprod(W, el))
    obs <- values[j, ]
    colSums(sweep(values, 2L, obs - 1e-12 * pmax(1, obs), ">="))
}
fixed <- matrix(sin(seq_len(n) * sqrt(2)) + cos(seq_len(n) * sqrt(5))/20, ncol = 1)
ranks <- vapply(seq_len(ncol(A)), function(j) extreme_counts(fixed, j), 0.0)
if (!anyDuplicated(catalog$signature[catalog$design == "local_search"])) {
stopifnot(min(ranks) == 2L, sum(ranks <= 4L) == 4L, all(ranks %% 2L == 0L),
          extreme_counts(matrix(0, n, 1), 1L) == 80L)
} else stopifnot(all(ranks %% 2L == 0L), extreme_counts(matrix(0, n, 1), 1L) == 80L)

# Cross-check the fit and contamination blend against literal implementations.
x <- configs[[1]]
eta0 <- baseline + sin(seq_len(n)) + log(.5) * x$arm
eta_direct <- vapply(seq_len(n), function(i) {
    ww <- G[i, ] * (x$arm != x$arm[i])
    r <- -expm1(-sum(ww)/kappa[i])
    (1 - .35 * r) * eta0[i] + .35 * r * weighted.mean(eta0, ww)
}, 0.0)
blend <- function(x, cc) diag(1 - cc * x$exposure) + cc * x$exposure * x$cross_mean
stopifnot(max(abs(eta_direct - blend(x, .35) %*% eta0)) < 1e-12)
qcheck <- lm(eta_direct ~ x$arm + factor(v$strat) + baseline)
check <- coef(summary(qcheck))[2, ]
stopifnot(abs(check[1] - crossprod(x$weight, eta_direct)) < 1e-12,
          abs(check[2] - sqrt(sum(qr.resid(x$projection, eta_direct)^2)/df * x$scaled_var)) < 1e-12)

simulate <- function(model, scenario, seed, trials) {
    cc <- if (scenario == "sharp_null") 0 else .35
    delta <- if (scenario == "alternative") log(.5) else 0
    L <- t(chol(covariance[[model]]))
    set.seed(seed)
    # Each independent trial draws one of the 80 orientations with equal mass.
    # Grouping draws by orientation permits matrix-valued fits with the same X.
    m_by_arm <- tabulate(sample.int(ncol(A), trials, replace = TRUE), ncol(A))
    reject <- cover <- exact_reject <- 0
    sum_error <- sum_sq <- 0
    for (j in which(m_by_arm > 0L)) {
        m <- m_by_arm[j]
        x <- configs[[j]]
        field <- L %*% matrix(rnorm(n * m), n, m)
        eta0 <- baseline + delta * x$arm + field
        eta <- if (cc == 0) eta0 else blend(x, cc) %*% eta0
        y <- matrix(rbinom(n * m, sizes, plogis(eta)), n, m)
        el <- log((y + .5)/(sizes - y + .5))
        est <- drop(crossprod(x$weight, el))
        half_width <- critical * sqrt(colSums(qr.resid(x$projection, el)^2)/df * x$scaled_var)
        stopifnot(all(is.finite(est)), all(is.finite(half_width)))
        rej <- abs(est) > half_width
        cov <- abs(est - delta) <= half_width
        reject <- reject + sum(rej)
        cover <- cover + sum(cov)
        if (scenario == "sharp_null") exact_reject <- exact_reject + sum(extreme_counts(el, j) <= 4L)
        sum_error <- sum_error + sum(est - delta)
        sum_sq <- sum_sq + sum((est - delta)^2)
    }
    if (scenario != "sharp_null") exact_reject <- NA_integer_
    mcse <- function(count) sqrt((count/trials) * (1 - count/trials)/trials)
    data.frame(structure = model, scenario, delta, c = cc, trials, seed,
               reject, ordinary_rejection = reject/trials, mcse_rejection = mcse(reject),
               cover, ordinary_coverage = cover/trials, mcse_coverage = mcse(cover),
               exact_reject, exact_rejection = exact_reject/trials, mcse_exact = mcse(exact_reject),
               bias = sum_error/trials, rmse = sqrt(sum_sq/trials))
}
grid <- expand.grid(structure = names(covariance), scenario = c("sharp_null", "zero_target", "alternative"),
                    stringsAsFactors = FALSE)
grid$seed <- 8416000L + seq_len(nrow(grid)) + as.integer(args[4])
trials <- if (mode == "production") 100000L else 4000L
if (mode == "benchmark") {
    grid <- grid[grid$structure == "shared10" & grid$scenario != "zero_target", ]
    grid$seed <- grid$seed + 100L
}
rates <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    simulate(grid$structure[i], grid$scenario[i], grid$seed[i], trials)
}))
write.csv(rates, file.path(out, "rates.csv"), row.names = FALSE, na = "")
if (mode == "production") {
    count_percent <- function(k) sprintf("%s (%.1f\\%%)", format(k, big.mark = ",", scientific = FALSE), 100*k/trials)
    labels <- c("Independent", "Shared at 10 km", "Shared at 50 km")
    text <- vapply(seq_along(covariance), function(i) {
        rs <- rates[rates$structure == names(covariance)[i], ]
        sharp <- rs[rs$scenario == "sharp_null", ]
        mix <- rs[rs$scenario == "zero_target", ]
        active <- rs[rs$scenario == "alternative", ]
        paste0(paste(c(labels[i], sprintf("%.3f", latent$ratio[i]), count_percent(sharp$reject),
                       count_percent(sharp$exact_reject), count_percent(mix$reject), count_percent(active$cover)),
                     collapse = " & "), " \\\\")
    }, "")
    writeLines(text, file.path(out, "table.tex"))
}
print(rates)
