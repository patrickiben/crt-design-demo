# Float check for the plan review (2026-12-02). Rough numbers, no simulation, nothing certified.
# Question: how much of the site-level bias reduction comes from the gravity mass (examined count)
# being the same number as the binomial weight (examined count)?
# engine_head_lines_1_100.R = lines 1-100 of the deposited engine, unchanged (data, G, kappa, 6,000 allocations, pools).
source("engine_head_lines_1_100.R")
S_of <- function(G, A) { k <- 0.5*rowSums(G); E <- A*(G %*% (1-A)) + (1-A)*(G %*% A); 1 - exp(-E/k) }
flux <- function(G, A) 2*colSums(A*(G %*% (1-A)))
elite <- function(crit) order(rank(bal_vec) + rank(crit))[1:40]
w <- v$N/sum(v$N); k <- -log(0.5)*2*0.35      # naive bias is roughly k * (weighted mean s) at c = 0.35
rep1 <- function(lab, S, pool) cat(sprintf("%-58s mean s: equal %.3f  N-weighted %.3f | rough naive bias: equal %.3f  N-weighted %.3f\n",
  lab, mean(colMeans(S[,pool,drop=FALSE])), mean(colSums(S[,pool,drop=FALSE]*w)), k*mean(colMeans(S[,pool,drop=FALSE])), k*mean(colSums(S[,pool,drop=FALSE]*w))))
S <- S_of(G, A)
cat("A. Deposited setup (mass = examined count). Deposited naive bias: binomial SR 0.289, CRR 0.164; site-level (ICC 0.05) SR 0.278, CRR 0.239\n")
rep1("SR  (all 6,000)", S, SR_pool); rep1("CCR (balance only)", S, CR_pool); rep1("CRR (balance + flux, deposited)", S, CRR_pool)
ut <- G[upper.tri(G)]; so <- sort(ut, decreasing=TRUE)
cat(sprintf("\nB. Flux concentration: of %d pairs, top 1 carries %.1f%%, top 5 %.1f%%, top 10 %.1f%% of all gravity flux\n", length(ut), 100*so[1]/sum(ut), 100*sum(so[1:5])/sum(ut), 100*sum(so[1:10])/sum(ut)))
top <- which(G == max(G), arr.ind=TRUE)[1,]; cat(sprintf("   top pair: sites %d and %d, examined %d and %d, %.2f km apart\n", top[1], top[2], v$N[top[1]], v$N[top[2]], D[top[1],top[2]]))
cat(sprintf("   share of a site's own gravity owed to its single biggest neighbor: median %.2f, range %.2f to %.2f\n", median(apply(G,1,max)/rowSums(G)), min(apply(G,1,max)/rowSums(G)), max(apply(G,1,max)/rowSums(G))))
cat(sprintf("   Spearman correlation across the 6,000 allocations, total flux vs mean s: equal-weight %.2f, N-weighted %.2f\n", cor(contam_vec, colMeans(S), method="spearman"), cor(contam_vec, colSums(S*w), method="spearman")))
cat("\nC. Same masses, but pick the elite 40 by mean exposure share s instead of total flux\n")
rep1("elite by balance + equal-weight mean s", S, elite(colMeans(S))); rep1("elite by balance + N-weighted mean s", S, elite(colSums(S*w)))
cat("\nD. Equal masses (pure 1/d^2, no mass information), design and truth both\n")
G1 <- 1/(Dfloor^2); diag(G1) <- 0; S1 <- S_of(G1, A)
rep1("SR", S1, SR_pool); rep1("CRR (balance + flux)", S1, elite(flux(G1, A))); rep1("elite by balance + equal-weight mean s", S1, elite(colMeans(S1)))
cat("\nE. Crossed: design on one mass, truth on the other\n")
rep1("design examined-mass flux, truth equal masses", S1, CRR_pool); rep1("design equal-mass flux, truth examined masses", S, elite(flux(G1, A)))
cat("\nF. Masses shuffled among sites (same spread as examined counts, unrelated to the binomial weight), 20 shuffles, design and truth both\n")
set.seed(1); res <- t(sapply(1:20, function(i) { m <- sample(v$dens); Gp <- outer(m,m)/(Dfloor^2); diag(Gp) <- 0; Sp <- S_of(Gp, A); e <- elite(flux(Gp, A))
  c(SR_eq=mean(colMeans(Sp)), CRR_eq=mean(colMeans(Sp[,e])), SR_w=mean(colSums(Sp*w)), CRR_w=mean(colSums(Sp[,e]*w))) }))
cat(sprintf("   mean s under SR: equal %.3f, N-weighted %.3f\n", mean(res[,"SR_eq"]), mean(res[,"SR_w"])))
cat(sprintf("   mean s under CRR: equal %.3f (range %.3f to %.3f), N-weighted %.3f (range %.3f to %.3f)\n", mean(res[,"CRR_eq"]), min(res[,"CRR_eq"]), max(res[,"CRR_eq"]), mean(res[,"CRR_w"]), min(res[,"CRR_w"]), max(res[,"CRR_w"])))
cat(sprintf("   rough naive bias under CRR: equal %.3f, N-weighted %.3f (SR about %.3f)\n", k*mean(res[,"CRR_eq"]), k*mean(res[,"CRR_w"]), k*mean(res[,"SR_w"])))
