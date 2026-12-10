# ============================================================================
# PROPOSED_hdbscan_screen_MAP.R  (public-data edition; closes audit item D8)
# HDBSCAN feasibility screen on the 57 frozen public Malaria Atlas survey sites (Uganda).
# Reports clusters and noise sites for minimum cluster sizes 2, 3 and 4 in the same
# kilometre coordinates the topological metric uses (UTM 36N easting/northing), with
# and without elevation (km) as a third coordinate. Result quoted in Section 3.1.1.
# Run from the archive root:
#   CCR_OUT=outputs Rscript code/PROPOSED_hdbscan_screen_MAP.R          (deposit)
#   CCR_OUT=supporting Rscript supporting/PROPOSED_hdbscan_screen_MAP.R (package)
# ============================================================================
suppressPackageStartupMessages({ library(sf); library(dbscan) })
OUT  <- Sys.getenv("CCR_OUT", "."); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
FROZ <- Sys.getenv("CCR_FROZEN_SITES", "data/map_uganda_sites_frozen_20260905.csv")
gd   <- read.csv(FROZ)
pts  <- sf::st_transform(sf::st_as_sf(gd, coords = c("lon", "lat"), crs = 4326), 32636)
xy   <- sf::st_coordinates(pts) / 1000
el   <- gd$elevation_m / 1000
rows <- list()
for (mp in 2:4) for (sp in c("2D_km", "3D_km")) {
  X <- if (sp == "2D_km") xy else cbind(xy, el)
  h <- dbscan::hdbscan(X, minPts = mp)
  rows[[length(rows) + 1]] <- data.frame(space = sp, minPts = mp, n_sites = nrow(gd),
    n_clusters = length(setdiff(unique(h$cluster), 0)), n_noise = sum(h$cluster == 0))
}
res <- do.call(rbind, rows)
print(res, row.names = FALSE)
write.csv(res, file.path(OUT, "PROPOSED_hdbscan_screen_MAP.csv"), row.names = FALSE)
cat(sprintf("dbscan %s; sites %d\n", as.character(packageVersion("dbscan")), nrow(gd)))
