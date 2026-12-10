# Run from any working directory with Rscript. Check the estimand on the simulation baselines.
arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script <- normalizePath(sub("^--file=", "", arg))
folder <- dirname(script)
pkg <- normalizePath(file.path(folder, "../.."))
foundation <- readRDS(file.path(pkg, "cache/ds_foundation.rds"))$gd
sites <- read.csv(file.path(pkg, "data/map_uganda_sites_frozen_20260905.csv"))
stopifnot(nrow(sites) == 57, max(abs(sites$prevalence - foundation$mrate_5 / 100)) < 1e-12,
          all(sites$examined == foundation$hhDensity))

baseline <- qlogis(sites$prevalence)
sigma <- sqrt(0.05 / 0.95 * pi^2 / 3)
marginal_risk <- function(logit_mean) {
    vapply(logit_mean, function(x) {
        integrate(function(z) plogis(x + sigma * z) * dnorm(z),
                  -Inf, Inf, rel.tol = 1e-11)$value
    }, numeric(1))
}
check <- function(delta) {
    fixed <- vapply(c(-2 * sigma, 0, 2 * sigma), function(u) {
        qlogis(plogis(baseline + u + delta)) - qlogis(plogis(baseline + u))
    }, numeric(length(baseline)))
    stopifnot(max(abs(fixed - delta)) < 1e-12)
    treat <- marginal_risk(baseline + delta)
    control <- marginal_risk(baseline)
    data.frame(
        conditional_target = delta,
        equal_site_marginal = qlogis(mean(treat)) - qlogis(mean(control)),
        examined_weighted_marginal = qlogis(weighted.mean(treat, sites$examined)) -
                                     qlogis(weighted.mean(control, sites$examined))
    )
}
result <- rbind(check(0), check(log(0.5)))
stopifnot(all(result[1, ] == 0))
write.csv(result, file.path(folder, "out/conditional_estimand.csv"), row.names = FALSE)
print(result, digits = 9)
