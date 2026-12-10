# Recovered 2026-12-02 from the session record: the shell command (Rscript -e) that wrote check2/data_facts_for_background.txt
# at 18:56 UTC. Run from the reframe folder with PKG set; the original output was piped through `cut -c1-240`:
#   Rscript check2/data_facts_for_background.R 2>&1 | cut -c1-240 > check2/data_facts_for_background.txt
P <- Sys.getenv("PKG"); f <- file.path(P, "cache/map_pr_uganda.rds"); stopifnot(file.exists(f)); pr <- readRDS(f); cat(class(pr), nrow(pr), "\n"); print(names(pr))
pr <- as.data.frame(pr); if (is.null(pr$prev)) pr$prev <- pr$positive/pr$examined
w <- pr[is.finite(pr$year_start)&pr$year_start>=2009&is.finite(pr$latitude)&is.finite(pr$longitude)&is.finite(pr$examined)&pr$examined>0&is.finite(pr$prev), ]
w$key <- paste(round(w$latitude,3), round(w$longitude,3))
agg <- do.call(rbind, lapply(split(w, w$key), function(g) data.frame(key=g$key[1], mass=sum(g$examined), prev=sum(g$prev*g$examined)/sum(g$examined))))
keep <- agg$key[agg$mass >= 30 & agg$prev > 0 & agg$prev < 1]; cat("aggregated points", nrow(agg), "analytic sites", length(keep), "\n")
u <- w[w$key %in% keep, ]; cat("survey rows behind the 57 sites:", nrow(u), "\n")
cat("year_start range:", range(u$year_start), " year_end range:", if (!is.null(u$year_end)) range(u$year_end, na.rm=TRUE) else NA, "\n")
m <- agg$mass[agg$key %in% keep]; cat("examined per site: min", min(m), "median", median(m), "max", max(m), "total", sum(m), "\n")
for (cn in intersect(c("source_id","citation1","site_id","method","rdt_type","lower_age","upper_age","rural_urban"), names(u))) { x <- u[[cn]]; cat("\n", cn, ": distinct", length(unique(x)), "\n"); if (length(unique(x)) <= 12) print(table(x, useNA="ifany")) else print(summary(x)) }
if (all(c("lower_age","upper_age") %in% names(u))) { cat("\nrows with upper_age <= 15:", sum(u$upper_age <= 15, na.rm=TRUE), "of", nrow(u), "; examined in those rows:", sum(u$examined[u$upper_age <= 15], na.rm=TRUE), "of", sum(u$examined), "\n"); print(table(lower=u$lower_age, upper=u$upper_age)) }
