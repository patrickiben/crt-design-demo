#!/usr/bin/env Rscript
# 2026-12-02. Numbers for Additional file 1 (Methods detail) that no earlier output holds: the published sources behind the
# 57 sites, and one table of the arm-label tilt for all twelve pools (three site designs, nine cluster pools), assembled
# from the arm-label checks and the simulated files. Run from the reframe folder with PKG set. Nothing is simulated.
options(width = 220); P <- Sys.getenv("PKG"); stopifnot(nzchar(P), dir.exists(P))
rd <- function(f) { stopifnot(file.exists(f)); read.csv(f, stringsAsFactors = FALSE) }
f4 <- function(x) formatC(x, format = "f", digits = 4)

# ---- 1. Sources, with the engine's filters (supporting/PROPOSED_design_selection_MAP.R, lines 36 to 41) ----
pr <- as.data.frame(readRDS(file.path(P, "cache/map_pr_uganda.rds"))); if (is.null(pr$prev)) pr$prev <- pr$positive / pr$examined
cat(sprintf("== 1. Cached survey points for Uganda: %d rows\n", nrow(pr)))
w <- pr[is.finite(pr$year_start) & pr$year_start >= 2009 & is.finite(pr$latitude) & is.finite(pr$longitude) & is.finite(pr$examined) & pr$examined > 0 & is.finite(pr$prev), ]
cat(sprintf("rows from 2009 on with coordinates, examined > 0, and a prevalence: %d\n", nrow(w)))
w$key <- paste(round(w$latitude, 3), round(w$longitude, 3))
agg <- do.call(rbind, lapply(split(w, w$key), function(g) data.frame(key = g$key[1], rows = nrow(g), mass = sum(g$examined), prev = sum(g$prev * g$examined) / sum(g$examined))))
keep <- agg$key[agg$mass >= 30 & agg$prev > 0 & agg$prev < 1]
cat(sprintf("merged points %d; dropped: examined < 30 %d, prevalence 0 %d, prevalence 1 %d; analytic sites %d; sites merged from more than one row %d\n",
  nrow(agg), sum(agg$mass < 30), sum(agg$mass >= 30 & agg$prev == 0), sum(agg$mass >= 30 & agg$prev == 1), length(keep), sum(agg$rows[agg$key %in% keep] > 1)))
u <- w[w$key %in% keep, ]
short <- function(s) { s <- gsub("<[^>]+>", "", s); s <- trimws(gsub("\\s+", " ", s)); a <- sub(",.*", "", s); y <- regmatches(s, regexpr("\\((19|20)[0-9]{2}\\)", s)); paste(a, if (length(y)) y else "(n.d.)") }
u$src <- vapply(u$citation1, short, "")
tab <- do.call(rbind, lapply(split(u, u$src), function(g) data.frame(source = g$src[1], records = nrow(g), sites = length(unique(g$key)), examined = sum(g$examined),
  years = paste(unique(range(g$year_start)), collapse = "-"), method = paste(names(table(g$method)), table(g$method), collapse = "; "),
  ages = paste(unique(paste(g$lower_age, g$upper_age, sep = "-")), collapse = ", "))))
tab <- tab[order(-tab$records), ]; print(tab, row.names = FALSE)
cat(sprintf("total: %d records, %d sources, %d examined\n", sum(tab$records), nrow(tab), sum(tab$examined)))
cat("\nfull first citations:\n"); for (s in unique(u$citation1)) cat(" -", trimws(gsub("\\s+", " ", gsub("<[^>]+>", "", s))), "\n")
write.csv(tab, "additional_files_numbers/out/af1_sources.csv", row.names = FALSE)

# ---- 2. Arm-label tilt, all twelve pools: allocations whose complement is in the pool, baseline tilt (treated minus
# control, logit), noise-free unadjusted bias with no effect at c = 0.35, and the simulated bias with no effect ----
cat("\n== 2. Arm-label tilt by pool (c = 0.35, no effect)\n")
cl <- rd("armswap_check/out/pools_complement_tilt_noisefree.csv"); cs <- rd("armswap_check/out/step4_null_bias_by_pool.csv")
site_null <- rd("armswap_check/out/site_noisefree_null_and_flip.csv")
sn <- site_null[site_null$estimator == "naive", ]
src <- function(file, lines) { e <- new.env(); eval(parse(text = readLines(file)[lines]), e); e }
Sys.setenv(CCR_CACHE = file.path(P, "cache"), CCR_OUT = tempdir()); S <- src("step2/icc_site_step2.R", 12:54); L0 <- qlogis(S$v$p0)
stilt <- vapply(c("SR", "CR", "CRR"), function(d) mean(vapply(S[[paste0(d, "_pool")]], function(j) { a <- S$A[, j]; mean(L0[a == 1]) - mean(L0[a == 0]) }, 0)), 0)
dep <- rd(file.path(P, "supporting/PROPOSED_icc_site_MAP.csv")); dep <- dep[abs(dep$icc - 0.05) < 1e-9, ]
site <- list(none = dep, k10 = rd("step2/out/step2_site_spatial_spatial_range10_nrep1000.csv"), k50 = rd("step2/out/step2_site_spatial_spatial_range50_nrep1000.csv"))
ssim <- sapply(names(site), function(s) { x <- site[[s]]; x <- x[x$estimator == "naive" & abs(x$delta) < 1e-9 & abs(x$c - 0.35) < 1e-9, ]; x$bias_lm[match(c("SR", "CR", "CRR"), x$design)] })
out <- rbind(
  data.frame(pool = c("SR", "CR", "CRR"), unit = "site", allocations = c(length(S$SR_pool), length(S$CR_pool), length(S$CRR_pool)), with_complement = 0,
             tilt = stilt, noisefree_null = sn$null_drawn[match(c("SR", "CR", "CRR"), sn$design)], sim_none = ssim[, "none"], sim_k10 = ssim[, "k10"], sim_k50 = ssim[, "k50"]),
  data.frame(pool = cl$pool, unit = "cluster", allocations = cl$allocations, with_complement = cl$with_complement, tilt = cl$tilt, noisefree_null = cl$nf_null_drawn,
             sim_none = cs$bias_c35[cs$structure == "none"][match(cl$pool, cs$pool[cs$structure == "none"])],
             sim_k10 = cs$bias_c35[cs$structure == "k10"][match(cl$pool, cs$pool[cs$structure == "k10"])],
             sim_k50 = cs$bias_c35[cs$structure == "k50"][match(cl$pool, cs$pool[cs$structure == "k50"])]))
print(data.frame(out[1:4], lapply(out[5:9], f4)), row.names = FALSE)
write.csv(out, "additional_files_numbers/out/af1_tilt_all_pools.csv", row.names = FALSE)

# ---- 3. Simulated Type I error of the three site analyses (c = 0, no effect), beside the exact variance ratios of
# check3/neon_claims_check.R, part B ----
cat("\n== 3. Simulated Type I error of the site analyses (c = 0, no effect; least squares, t interval)\n")
ti <- do.call(rbind, lapply(names(site), function(s) { x <- site[[s]]; x <- x[abs(x$delta) < 1e-9 & abs(x$c) < 1e-9, ]
  stopifnot(nrow(x) == 9, !anyDuplicated(paste(x$design, x$estimator)))
  data.frame(structure = s, design = x$design, analysis = x$estimator, replicates = x$n_lm, typeI = x$reject_lm) }))
ti$design <- factor(ti$design, c("SR", "CR", "CRR")); ti$analysis <- factor(ti$analysis, c("naive", "corezone", "adjusted"))
ti <- ti[order(ti$structure, ti$design, ti$analysis), ]; print(ti, row.names = FALSE)
write.csv(ti, "additional_files_numbers/out/af1_site_typeI.csv", row.names = FALSE)

# ---- 4. Records that report one survey twice (added after section 1 showed three sites merged from two records each):
# same site, months, ages, and examined count, one record by microscopy and one by rapid diagnostic test ----
cat("\n== 4. Sites merged from more than one record\n")
m <- u[u$key %in% agg$key[agg$rows > 1], ]
print(m[order(m$key), c("site_name", "latitude", "longitude", "month_start", "year_start", "month_end", "lower_age", "upper_age", "examined", "positive", "method")], row.names = FALSE)
sig <- paste(m$key, m$month_start, m$year_start, m$month_end, m$year_end, m$lower_age, m$upper_age, m$examined)
dup <- duplicated(sig); cat(sprintf("records that repeat another record's site, dates, ages, and examined count with another test: %d (examined %d)\n", sum(dup), sum(m$examined[dup])))
ex_rec <- tapply(u$examined, u$key, sum); ud <- u[!(u$key %in% m$key & duplicated(paste(u$key, u$month_start, u$year_start, u$month_end, u$year_end, u$lower_age, u$upper_age, u$examined))), ]
ex_ppl <- tapply(ud$examined, ud$key, sum)
cat(sprintf("examined per site, summed over records (as used): %d to %d, median %s, total %d\n", min(ex_rec), max(ex_rec), format(median(ex_rec)), sum(ex_rec)))
cat(sprintf("examined per site, each survey counted once: %d to %d, median %s, total %d; in records with upper age 15 or less: %d\n",
  min(ex_ppl), max(ex_ppl), format(median(ex_ppl)), sum(ex_ppl), sum(ud$examined[ud$upper_age <= 15])))
cat(sprintf("records with upper age 15 or less, as used: %d of %d records, %d examined\n", sum(u$upper_age <= 15), nrow(u), sum(u$examined[u$upper_age <= 15])))

# ---- 5. Simulated against noise-free bias with no effect (c = 0.35), in Monte Carlo standard errors ----
cat("\n== 5. Simulated minus noise-free bias with no effect, c = 0.35, by pool and variance structure\n")
smc <- sapply(names(site), function(s) { x <- site[[s]]; x <- x[x$estimator == "naive" & abs(x$delta) < 1e-9 & abs(x$c - 0.35) < 1e-9, ]
  x <- x[match(c("SR", "CR", "CRR"), x$design), ]; sqrt(x$n_lm / (x$n_lm - 1)) * sqrt(pmax(x$rmse_lm^2 - x$bias_lm^2, 0)) / sqrt(x$n_lm) })
cmc <- sapply(c("none", "k10", "k50"), function(s) cs$mcse_c35[cs$structure == s][match(cl$pool, cs$pool[cs$structure == s])])
mc <- rbind(smc, cmc); dif <- as.matrix(out[, c("sim_none", "sim_k10", "sim_k50")]) - out$noisefree_null; z <- dif / mc
zz <- data.frame(pool = out$pool, d_none = f4(dif[, 1]), d_k10 = f4(dif[, 2]), d_k50 = f4(dif[, 3]), z_none = round(z[, 1], 2), z_k10 = round(z[, 2], 2), z_k50 = round(z[, 3], 2), mcse_max = f4(apply(mc, 1, max)))
print(zz, row.names = FALSE)
w <- which(abs(dif) == max(abs(dif)), arr.ind = TRUE)
cat(sprintf("largest |difference| %s (%s, %s), %.2f Monte Carlo standard errors; cells beyond 2 SE: %d of %d; beyond 3 SE: %d\n",
  f4(max(abs(dif))), out$pool[w[1, 1]], c("none", "k10", "k50")[w[1, 2]], abs(z[w]), sum(abs(z) > 2), length(z), sum(abs(z) > 3)))

# ---- 6. LaTeX rows for the tables of Additional file 1, written from the numbers above (no number typed by hand) ----
f3 <- function(x) formatC(x, format = "f", digits = 3); big <- function(x) formatC(x, format = "d", big.mark = ",")
tex <- function(x) gsub("&", "\\\\&", x)
lims <- function(a) { p <- do.call(rbind, strsplit(strsplit(a, ", ")[[1]], "-")); lo <- min(as.numeric(p[, 1])); hi <- max(as.numeric(p[, 2])); paste0(format(lo), "--", format(hi)) }
label <- c("Brooker (2012)" = "Brooker et al. (2012), J Infect Dis 205:841--52", "Talisuna (2009)" = "Talisuna (2009), personal communication",
  "Betson (2014)" = "Betson et al. (2014), Parasitology 141:1880--90", "Al-Shehri (2016)" = "Al-Shehri et al. (2016), Trans R Soc Trop Med Hyg 110:597--603",
  "Proietti (2011)" = "Proietti et al. (2011), Am J Trop Med Hyg 84:830--7", "Wanzirah (2015)" = "Wanzirah et al. (2015), PLoS One 10:e0117396",
  "Nankabirwa (2013)" = "Nankabirwa et al. (2013), Am J Trop Med Hyg 88:1102--8", "Stothard (2011)" = "Stothard et al. (2011), Trans R Soc Trop Med Hyg 105:500--6")
lab <- ifelse(tab$source %in% names(label), label[tab$source], "Nsobya et al. (2021), Malar J 20:4$^{a}$")
meth <- gsub("Microscopy", "microscopy", tab$method)
t11 <- paste0(lab, " & ", tab$records, " & ", tab$sites, " & ", big(tab$examined), " & ", gsub("-", "--", tab$years), " & ", meth, " & ", vapply(tab$ages, lims, ""), "\\\\")
sg <- function(x) { v <- f4(x); v <- sub("^-(0\\.0000)$", "\\1", v); sub("^-", "$-$", v) }
plab <- c(SR = "Sites, simple randomization", CR = "Sites, balance", CRR = "Sites, balance and low exposure",
  "SR-cluster" = "Clusters, all three resolutions", "CR-cluster" = "Clusters, top 40 by the balance metric", "CC-cluster" = "Clusters, top 40 by the leakage metric",
  TRIM = "Clusters, top 40 by balance and leakage", CORE = "Clusters, top 40, composite without topology", FULL = "Clusters, top 40 of the composite",
  "SR-K8" = "Clusters, $K=8$", "SR-FULLmix" = "Clusters, the composite's partition mix", "SR-Spec8" = "Clusters, spectral partition at $K=8$")
stopifnot(all(out$pool %in% names(plab)))
t_tilt <- with(out, paste0(plab[pool], " & ", big(allocations), " & ", with_complement, " & ", sg(tilt), " & ", sg(noisefree_null), " & ", sg(sim_none), " & ", sg(sim_k10), " & ", sg(sim_k50), "\\\\"))
excluded <- site_null[site_null$estimator == "corezone", ]
stopifnot(nrow(excluded) == 3L, setequal(excluded$design, c("SR", "CR", "CRR")))
excluded <- excluded[match(c("SR", "CR", "CRR"), excluded$design), ]
excluded_bias <- sub("^-", "$-$", formatC(excluded$null_drawn, format = "f", digits = 6))
t_tilt <- c(t_tilt, "\\midrule",
            "\\multicolumn{8}{@{}l}{\\textit{Noise-free site bias with the most exposed sites excluded}}\\\\",
            sprintf("Sites, simple randomization & & & & %s & & &\\\\", excluded_bias[1]),
            sprintf("Sites, balance & & & & %s & & &\\\\", excluded_bias[2]),
            sprintf("Sites, balance and low exposure & & & & %s & & &\\\\", excluded_bias[3]))
vr <- read.table(text = readLines(file.path(P, "reframe_runs/check3/neon_claims_check_output.txt"))[c(65:73, 75:83)], col.names = c("range_km", "design", "analysis", "allocations", "ratio", "mean_of_ratios", "approx_type1"))
stopifnot(nrow(vr) == 18, identical(sort(unique(vr$range_km)), c(10L, 50L)), all(vr$analysis %in% c("naive", "corezone", "adjusted")))
key <- c(k10 = 10, k50 = 50); ti$range_km <- key[ti$structure]; vr$typeI <- ti$typeI[match(paste(vr$range_km, vr$design, vr$analysis), paste(ti$range_km, ti$design, ti$analysis))]
stopifnot(!anyNA(vr$typeI))
dn <- c(SR = "Simple randomization", CR = "Balance", CRR = "Balance and low exposure"); an <- c(naive = "unadjusted", corezone = "most exposed excluded", adjusted = "adjusted for exposure")
t_ratio <- with(vr, paste0(range_km, "~km & ", dn[design], " & ", an[analysis], " & ", big(allocations), " & ", f3(ratio), " & ", f3(approx_type1), " & ", f3(typeI), "\\\\"))
hd <- "% Written by additional_files_numbers/af1_numbers.R, section 6. Do not edit by hand."
writeLines(c(hd, t11), "additional_files_numbers/out/af1_table_1_1.tex"); writeLines(c(hd, t_tilt), "additional_files_numbers/out/af1_table_1_3.tex")
writeLines(c(hd, t_ratio), "additional_files_numbers/out/af1_table_1_2.tex")
cat("\n== 6. LaTeX rows written to additional_files_numbers/out/af1_table_1_1.tex, af1_table_1_2.tex, and af1_table_1_3.tex\n")
