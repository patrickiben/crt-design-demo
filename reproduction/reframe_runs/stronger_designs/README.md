# Locally improving site allocations

This post hoc design sensitivity uses the original 57 survey coordinates and archived gravity masses. Within each latitude stratum and each of the 40 starting balance-and-low-flux assignments, the search exchanges a treated and a control site. Each move lowers mean saturated exposure and must leave baseline imbalance no higher than it was at that start. At each step, the search chooses the best admissible exchange. Its inputs are site coordinates, examination counts, baseline prevalence and stratum. It uses the assumed inverse-square exposure mapping. It neither selects on a simulated outcome nor requires a specified effect, contamination strength or residual risk covariance. Agreement between its design and generating kernels is an assumption. The corresponding outcome-kernel sensitivity is in [stronger_kernel](../stronger_kernel/README.md).

The starting sites were selected from 6,000 random candidates. The exchanges can produce assignments outside those original candidates. The sampler keeps the probability of each start, including multiplicity if two starts converge to the same allocation. On the original geography and candidate seed, there are 40 different terminals and 80 equiprobable oriented allocations after fair relabeling. Each site then has treatment probability one half. Eleven pairs of sites are always assigned to the same arm. Neither global treatment nor global control is possible. The assigned contrast is an estimate of the model-defined target outside the observed assignment support.

The independent check considers every allowed single swap for each terminal under the starting balance constraint, using a direct matrix calculation in R. No tested swap improved exposure by more than the prespecified numerical tolerance of 1e-12. This establishes local optimality for that neighborhood. The procedure does not enumerate all balanced site assignments.

The [calibration analysis](calibration/README.md) evaluates ordinary site-level inference on these same 80 orientations and an allocation-based sharp-null test. Its results accompany the RMSE comparisons in Additional file 1.

`candidate_spread/` repeats the search from seven more random candidate sets and in the eight rebuilt catalogs of `../seed_stability/`, and calibrates the 16 searched designs; its [guide](candidate_spread/README.md) lists the runs.

## Runs and outputs

Run from this directory after extracting both journal archives. Choose an unused, writable directory for new outputs.

```sh
Rscript --vanilla all_pools.R /path/to/new-results production 4
Rscript --vanilla summarise_grid.R /path/to/new-results
```

For a short performance check, substitute `benchmark` for `production` and give another new directory. The full summary requires 100 independent batches of 200 risk-field/allocation draws per covariance structure. Each draw evaluates both arm labelings with equal weight. Outcomes use the three paired-assay samples counted once as binomial denominators, while the archived gravity masses and baseline proxies remain fixed. The site estimator and cluster ANCOVA are both unadjusted for exposure. All nine original cluster designs retain their actual sampling weights, including the two-stage sampling of the composite-matched partition mixture. The 29 strength levels are 0 to 0.6 by 0.025, then 0.7, 0.8, 0.9 and 1.

The original narrower experiment is documented by `stronger.R`, `search.cpp`, `candidate_search.csv`, `outcome_batches.csv`, and `direct_results.csv`. It checked 3 cluster comparators and several site alternatives at strength 0.35. To rerun it with its fixed historical seeds and six workers, use a working copy of the extracted package and run `Rscript --vanilla stronger.R` in this directory. It writes the three CSVs in the working copy. The eight candidate-set seeds give 39 or 40 distinct best-of-start allocations and a fair-label noise-free bias range of 0.13565 to 0.14379. The all-pool stochastic experiment uses the original candidate seed and independent outcome seeds.

| File in `grid/` | Contents |
|---|---|
| `batches.csv.gz` | Paired batch MSEs and mean errors for every design, structure and strength, with seeds. |
| `performance.csv` | Bias, RMSE, MSE and Monte Carlo standard errors by design. |
| `moderate_comparisons.csv` | Local site minus comparator bias and RMSE at strength 0.35, paired Monte Carlo standard errors and simultaneous 95% intervals over 66 contrasts. |
| `grid_comparisons.csv` and `crossings.csv` | Paired MSE differences, simultaneous 95% intervals over all 783 cluster comparisons, and first observed sign-change interpolations with neighboring strengths of resolved opposite sign. These grid brackets describe Monte Carlo evidence at the tested strengths. |
| `cluster_ordering.csv` | Pairwise cluster MSE differences at strength 0.35 with intervals simultaneous across 108 comparisons, to assess uncertainty about which cluster design performed best. |
| `site_support.csv`, `site_allocations.csv`, `pool_weights.csv` and `local_optima.csv` | Marginal and joint assignment support, every signed site treatment vector and mass, pool sampling weights and terminal swap checks. |

All conditional differences use common risk-field draws and matched batches. Draws of design-specific assignments and binomial outcomes are made within each batch. For an RMSE difference, the paired delta-method Monte Carlo error uses the covariance of the two batch MSEs. Simultaneous intervals use Bonferroni-adjusted two-sided t critical values with 99 degrees of freedom for the declared family. The files separately identify the finite support, the spread across candidate seeds, and Monte Carlo variability conditional on the one candidate catalogue used for the grid. The original 40 balance-and-low-flux site allocations have a separate [covariance-aware inference comparison](../stronger_inference/README.md).
