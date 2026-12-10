#!/usr/bin/env Rscript
# Run from this directory. Usage: Rscript --vanilla all_pools.R OUTPUT [benchmark|production] [workers]
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 1L || length(args) > 3L) stop("Supply output directory, optional mode and worker count")
outdir <- normalizePath(args[1], mustWork=FALSE)
if (dir.exists(outdir)) stop("Choose a new output directory")
mode <- if (length(args) >= 2L) match.arg(args[2], c("benchmark", "production")) else "production"
cores <- if (length(args) >= 3L) as.integer(args[3]) else 3L
stopifnot(length(cores) == 1L, is.finite(cores), cores >= 1L, cores <= parallel::detectCores())
if (.Platform$OS.type == "windows" && cores > 1L) stop("On Windows use one worker")
dir.create(outdir, recursive=TRUE)
source_names <- c("stronger.R", "search.cpp", "../crossover_check/run.R", "../crossover_check/direct.cpp",
                  "../step2/icc_site_step2.R", "../step4/icc_objectives_step4.R")
source_hashes <- c("0fba5881132a53639cce8fddec90f55e2e0fba2970d39f6472a4d649fdbf4485",
                   "bfd8fa7c82c8a9682f13e9a7b0d49cdcd49dfc32926e1527aabc84d3297f7514",
                   "18c9f4cd65f20882d30fa56d684d4f1fb9d1959000dd6e6750f9128d27669c1a",
                   "afb8852bb27edc0b7dd33381fe4b85668162097947e9cbd179b54227a27e96df",
                   "540fcee67cf4d562cf10980ab51b86aa220ac0f56fb968f44a656f7ba32ee3c0",
                   "2b8fb2d14e362086f75b6d4d8721386b25fb25f1578cbde2cb3135f77660000b")
stopifnot(identical(unname(vapply(source_names, digest::digest, "", algo="sha256", file=TRUE)), source_hashes))
src <- readLines("stronger.R")
last <- grep('^write.csv[(]do.call', src)
first <- grep('^own <- getwd', src)
stopifnot(length(first) == 1L, length(last) == 1L)
eval(parse(text=src[first:(last - 1L)]))
candidate_summary <- do.call(rbind, res)
reference <- read.csv("candidate_search.csv")
stopifnot(isTRUE(all.equal(candidate_summary, reference, tolerance=1e-10, check.attributes=FALSE)))
write.csv(candidate_summary, file.path(outdir, "candidate_search.csv"), row.names=FALSE)

# All admissible swaps at the terminal allocations, recomputed using direct R matrix operations.
optimized <- original$local_search
starting <- original$raw
starts <- ncol(optimized)
neighbor_checks <- vector("list", starts)
for (j in seq_len(starts)) {
    a <- optimized[,j]
    pairs <- expand.grid(from=which(a == 1), to=which(a == 0))
    pairs <- pairs[S$v$strat[pairs$from] == S$v$strat[pairs$to],]
    alternatives <- matrix(a, nrow=n, ncol=nrow(pairs))
    alternatives[cbind(pairs$from, seq_len(nrow(pairs)))] <- 0
    alternatives[cbind(pairs$to, seq_len(nrow(pairs)))] <- 1
    allowed <- apply(alternatives, 2, S$bal_score) <= S$bal_score(starting[,j]) + 1e-12
    exposure <- function(allocation) {
        cross <- allocation*(C$G %*% (1-allocation)) + (1-allocation)*(C$G %*% allocation)
        colMeans(1-exp(-cross/C$kappa))
    }
    current <- exposure(matrix(a,ncol=1))
    minimum <- if (any(allowed)) min(exposure(alternatives[,allowed,drop=FALSE])) else Inf
    stopifnot(minimum >= current - 1e-12)
    neighbor_checks[[j]] <- data.frame(start=j, admissible_swaps=sum(allowed), exposure=current,
                                       best_neighbor=minimum, starting_balance=S$bal_score(starting[,j]),
                                       final_balance=S$bal_score(a))
}
write.csv(do.call(rbind, neighbor_checks), file.path(outdir, "local_optima.csv"), row.names=FALSE)

signature <- function(x) paste(as.integer(x), collapse="")
support_rows <- list()
support <- do.call(rbind, lapply(names(original), function(design) {
    a <- original[[design]]
    whole <- cbind(a, 1-a)
    signatures <- apply(whole, 2, signature)
    mass <- table(signatures)/ncol(whole)
    support_rows[[design]] <<- data.frame(design, signature=names(mass), probability=as.numeric(mass))
    signed <- 2*whole-1
    corr <- tcrossprod(signed)/ncol(whole)
    pairs <- corr[upper.tri(corr)]
    stopifnot(all(rowMeans(whole) == .5), abs(sum(mass)-1) < 1e-12)
    data.frame(design, starts=ncol(a), distinct_starts=length(unique(signatures[seq_len(ncol(a))])),
               fair_orientations=length(mass), min_assignment_mass=min(mass), max_assignment_mass=max(mass),
               marginal_min=min(rowMeans(whole)), marginal_max=max(rowMeans(whole)),
               always_same=sum(abs(pairs-1) < 1e-12), always_opposite=sum(abs(pairs+1) < 1e-12),
               pair_count=length(pairs), includes_global_arm=any(colSums(whole) %in% c(0,n)))
}))
write.csv(support, file.path(outdir,"site_support.csv"), row.names=FALSE)
write.csv(do.call(rbind, support_rows), file.path(outdir,"site_allocations.csv"), row.names=FALSE)

new <- calc(optimized)
assignment <- cbind(arm, optimized)
contrasts <- cbind(weights, new$w)
inverse_exposure <- cbind(invE, 1/new$E)
saturation <- cbind(sat, new$s)
pool[["local_search"]] <- ncol(arm) + seq_len(starts)
cdf[["local_search"]] <- seq_len(starts)/starts
stopifnot(length(C$pools) == 9L, identical(names(pool), names(cdf)), "CRR" %in% names(pool))
prob <- function(x) diff(c(0,x))
pool_mass <- lapply(cdf, prob)
stopifnot(all(vapply(pool_mass, function(p) min(p)>0 && abs(sum(p)-1) < 1e-12, TRUE)))
mix_ids <- C$pools[["SR-FULLmix"]]
mix <- tapply(pool_mass[["SR-FULLmix"]], C$part[mix_ids], sum)
target <- C$mix[names(mix)]/sum(C$mix)
stopifnot(max(abs(mix-target)) < 1e-12)
pool_summary <- do.call(rbind, lapply(names(pool), function(nm)
    data.frame(design=nm, base_rows=length(pool[[nm]]), min_row_mass=min(pool_mass[[nm]]),
               max_row_mass=max(pool_mass[[nm]]), orientation_probability=.5)))
write.csv(pool_summary, file.path(outdir,"pool_weights.csv"), row.names=FALSE)

grid <- c(seq(0,.6,by=.025), .7, .8, .9, 1)
size <- if (mode == "production") 200L else 50L
batches <- if (mode == "production") 100L else 3L
jobs <- expand.grid(structure=seq_along(structures), batch=seq_len(batches))
batch_files <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
    s <- jobs$structure[i]
    batch <- jobs$batch[i]
    seed <- 7850000L + 1000L*s + batch + if (mode == "benchmark") 50000L else 0L
    set.seed(seed)
    x <- run_batch(size, assignment, contrasts, inverse_exposure, saturation, C$G, roots[[s]],
                   b, n_orig, n_distinct, pool, cdf, grid)
    error <- attr(x, "bias")
    key <- expand.grid(design=names(pool), strength=grid, stringsAsFactors=FALSE)
    # The paired-assay-once denominator is the specified outcome size for this sensitivity.
    data.frame(structure=structures[s], batch, seed, key, mse=as.vector(apply(x[,,,2],2:3,mean)),
               bias=as.vector(apply(error[,,,2],2:3,mean)))
}, mc.cores=cores, mc.set.seed=FALSE)
stopifnot(all(vapply(batch_files, is.data.frame, TRUE)))
out <- do.call(rbind, batch_files)
con <- gzfile(file.path(outdir,"batches.csv.gz"), "wt")
write.csv(out, con, row.names=FALSE)
close(con)
cat(sprintf("%s: %d batches of %d independent paired draws in each of %d structures, %d designs, %d strengths, %d workers\n",
            mode,batches,size,length(structures),length(pool),length(grid),cores))
