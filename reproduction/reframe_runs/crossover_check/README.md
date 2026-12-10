# Direct comparison of site and whole-cluster RMSE

The estimand is the conditional site log odds ratio, log(0.5). Each design was evaluated on 57 Ugandan survey sites, at latent ICC 0.05, on the grid c = 0, 0.025, …, 0.400. Two site designs and nine whole-cluster pools produced 54 comparisons across three covariance structures. Repeating each comparison under two binomial denominators gives 108 curves. Directly observed grid differences guide inference. Within-cell interpolants summarize where the observed differences change sign.

| Latent variation | Simple site randomization | Balance plus low flux |
|---|---:|---:|
| Independent | 0.102–0.135 | 0.128–0.162 |
| Shared at 10 km | 0.148–0.178 | 0.175–0.207 |
| Shared at 50 km | 0.179–0.222 | 0.207–0.257 |

The entries span the descriptive crossings over the nine cluster pools, with denominators counting each paired-assay sample once. All 108 curves changed observed sign once. Each also had a single negative-to-positive transition among the grid points whose signs were resolved by simultaneous 95% Monte Carlo intervals. Every such bracket was at most 0.050 wide. The earliest bracket with paired assays counted once was [0.075, 0.125] for simple site randomization versus the CORE pool with independent latent variation. The latest was [0.225, 0.275] for the two-criterion site design versus CC-cluster at 50 km. The grid does not establish uniqueness between neighboring strengths. These are design and model comparisons on this geography.

All 54 simultaneous brackets matched across denominator settings. The change in the within-cell interpolant ranged from −0.00009194 to +0.00014434. Its paired Monte Carlo standard error ranged from 0.00002964 to 0.00007302. Only the binomial sizes at Kahihi, Walukuba and Nagongera changed. Survey prevalences, allocation pools, geographic kernels and their examined-count masses were held fixed. The comparison therefore isolates the denominator in the outcome model.

## Simulation and verification

1. The setup sections of the existing step 2 site and step 4 cluster scripts regenerate the deposited allocation pools. Simple site randomization samples from 6,000 stratum-balanced allocations. The two-criterion pool contains 40. The cluster pools reuse the original memberships. SR-FULLmix draws its partition with the FULL pool's frequencies and then samples uniformly within the partition. All sites, baselines and coordinates are checked across the two engines.
2. Each variance structure has 20,000 independent draws, in 100 batches of 200. For each draw and design, both orientations of the sampled allocation receive equal weight. These are 40,000 simulated trials for a design, strength and denominator. The shared latent site field within a draw pairs pool comparisons, both orientations, all strengths and both count regimes. Binomial draws are independent across strengths, orientations and designs conditional on these inputs. At the three affected sites, the draw counting each paired-assay sample once and a second independent binomial draw with the same event probability sum to the original-count outcome. Both regimes have their exact binomial marginals.
3. Independent fields have variance σ²I. Shared fields have covariance σ²[I + exp(−D/r)]/2 with σ² = (0.05/0.95)π²/3. The Cholesky factors reproduce the target matrices to within 1e−12 after dividing by σ². The older native generator adds 1e−10 on the spatial correlation diagonal before factoring the spatial component, a relative diagonal perturbation of 5e−11 in the combined covariance. The direct simulation uses the stated covariance.
4. For each trial, the program generates the prescribed gravity blend and binomial counts, forms the 0.5-corrected empirical logits, and evaluates the treatment coefficient. The precomputed coefficient weights implement ordinary least squares on sites and unweighted cluster ANCOVA on cluster means, both with baseline and stratum. Reversing the arms reverses the coefficient weights. Validation uses direct R checks of the blend and independent calls to lm in each orientation, variance structure and denominator setting. The largest differences were 8.88e−16 for the log odds and 9.99e−16 for the coefficients.
5. Paired squared-error differences (site minus cluster) are averaged across independent batches. Positive differences favor clusters. Their signs agree with the corresponding RMSE differences. Pointwise 95% intervals use a Student critical value with 99 degrees of freedom. Bonferroni-adjusted intervals use the same batch approximation and control the Monte Carlo comparison family of 1,836 grid points across designs, covariance structures and denominators. The code retains reversals and unresolved grid signs. There is no monotonicity constraint. Delta-method standard errors for RMSE and the denominator shift use paired batch covariances. These intervals quantify simulation error under the specified scenario.
6. The qualified benchmark used 120 orientation pairs per structure, all 17 strengths and all 11 designs. On the 16-core, 64 GiB Mac, it took 0.221 seconds for the simulation with three workers and 4.39 seconds end to end. Production used eight workers. Simulation elapsed time was 13.069 seconds. The complete run took 15.51 seconds wall time, 103.29 seconds user CPU and 0.94 seconds system CPU. The process resource receipt reports 386,711,552 bytes maximum RSS. It does not measure aggregate residency of all forked workers. The replay checksum report covers the batch summaries, derived numerical outputs and the supplemental table rows.

## Output files

- `design_performance.csv` holds bias, MSE, RMSE and Monte Carlo errors in each simulated cell.
- `paired_comparisons.csv` gives RMSE differences, MSE differences and their paired Monte Carlo standard errors, plus both sets of intervals for MSE differences.
- `crossing_brackets.csv` gives the observed sign sequence and its adjacent grid points, interpolants, and the pointwise and simultaneous sign-supported brackets for each curve. In the sequences, minus favors the site design, plus favors clusters and a question mark denotes an unresolved sign.
- `crossing_ranges.csv` gives the ranges over nine cluster pools. `crossover_ranges_table.tex` gives the rows with paired assays counted once used by Additional file 1.
- `denominator_sensitivity.csv` pairs the two within-cell interpolants and includes Monte Carlo errors conditional on their observed bracketing grid segments.
- `production_batches.csv.gz` stores sufficient batch summaries for every reported direct comparison. `benchmark_batches.csv.gz` stores the smaller timing run. Seeds are included. `native_reference.R` and `native_reference.csv` document the separate implementation cross-check.
- `with_balance_only/` reruns this comparison with selection for balance alone as a third site design; its README gives the commands and the files.
- `sources_sha256.txt` identifies the original candidate-generation code and native caches. `benchmark.log`, `production.log` and `replay.log` record validation, timing and replay.

The historical machine-readable label `distinct_children` denotes one observation per paired-assay sample. MAP provides aggregate records without participant linkage across survey rounds or studies. Thus 10,281 counts examinations after paired assays are counted once.

## Reproduction

Run from this folder with R, a C++ compiler, the Rcpp package and the existing package dependencies installed. This run used R 4.6.0 and Rcpp 1.1.1.1.1. Parallel production uses forked workers on macOS or Linux. A worker count of one runs the same independent batch seeds serially. The scripts read the native inputs from this package and compile the C++ helper in the R temporary directory. Outputs are written to the working directory. The summarizer also reads the supplied compressed batch file directly.

```sh
shasum -a 256 -c sources_sha256.txt
Rscript --vanilla run.R validation
Rscript --vanilla run.R benchmark 30 4 3
Rscript --vanilla run.R production 200 100 8
Rscript --vanilla summarise.R production
Rscript --vanilla denominator.R
shasum -a 256 -c replay_expected.sha256
```
