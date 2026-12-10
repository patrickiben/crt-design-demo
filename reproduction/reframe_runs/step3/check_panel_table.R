B <- read.csv("step3/out/step3_cluster_site_panel_rangenone_nrep1500.csv"); a <- abs(B$delta - log(0.5)) < 1e-3
g <- function(p, e, cc, col) B[B$pool == p & B$estimator == e & a & B$c == cc, col]
f3 <- function(x) ifelse(round(x * 1e4) %% 10 == 5, sprintf("%.4f", x), sprintf("%.3f", x))
nm <- c("P-CLARA-8"="CLARA, K = 8","P-Ward-8"="Ward, K = 8","P-Kmeans-8"="K-means, K = 8","P-Spectral-8"="Spectral, K = 8","P-Kmeans-12"="K-means, K = 12","P-Spectral-12"="Spectral, K = 12","P-Kmeans-16"="K-means, K = 16","P-Spectral-16"="Spectral, K = 16")
md <- readLines("STEP3_RESULT.md"); bad <- 0
for (p in names(nm)) {
  exp <- c(f3(g(p,"naive",0.35,"bias_cl")), f3(g(p,"naive",0.35,"rmse_cl")), f3(g(p,"naive",0.35,"cover_cl")), f3(g(p,"naive",0.35,"reject_cl")), f3(g(p,"naive",0,"reject_cl")), f3(g(p,"corezone",0.35,"bias_cl")))
  hit <- md[startsWith(md, paste0("| ", nm[p], " |"))]; cells <- trimws(strsplit(hit, "|", fixed = TRUE)[[1]]); cells <- cells[nzchar(cells)][-1][-2]
  if (!identical(cells, exp)) { bad <- bad + 1; cat("MISMATCH", nm[p], "\n  file:", cells, "\n  csv: ", exp, "\n") } }
cat("panel table rows checked against the CSV:", length(nm), "mismatches:", bad, "\n")
