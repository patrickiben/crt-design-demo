# Survey, geography, and design numbers

Added on 7 December 2026. Some numbers of the main text and Additional file 1 come from the survey records, the frozen site geography, and the design tables, and some from the primary cells with the no-effect tilt removed. They were computed for the check of the text against its sources made on 4 December 2026, whose files are not part of this release. This folder computes them again in the package, from the cache and the deposited files, and keeps the results in `out/`. `design_inputs.R` is the R script of that check with only its output folder changed; its first lines say so. `text_numbers.py` applies the rules of that check's Python code to the files that `design_inputs.R` writes and to deposited files, with the Python standard library only. No simulation.

## How to run

From the package root:

```
zsh reframe_runs/design_survey_numbers/run_all.zsh
```

It runs the two steps from the package root and writes their output to `logs/`:

```
Rscript --vanilla reframe_runs/design_survey_numbers/design_inputs.R
python3 -B reframe_runs/design_survey_numbers/text_numbers.py
```

On 7 December 2026, with R 4.6.0 (lme4 2.0.1) and Python 3.14.7, the two steps took five seconds. `design_inputs.R` reads the design setup lines of `../step2/icc_site_step2.R` and `../step2/icc_objectives_step2.R` and the cache, and stops unless the unadjusted noise-free bias with no effect of every cluster pool equals `nf_null_drawn` of `../armswap_check/out/pools_complement_tilt_noisefree.csv` within 10^-12. It fixes its one random draw, the 1,500 of the 6,000 simple-randomization allocations used for the variance ratios, with `set.seed(3)`, so a rerun on the same platform writes the same files byte for byte. A rerun on 7 December 2026 under Linux (aarch64, R 4.6.0 with OpenBLAS, Python 3.12.3) changed eight of the 20 files by at most 1e-13 in absolute value; values that are zero up to rounding, such as the zero tilts, can differ in every digit. The eight tables of `design_inputs.R` and `out/primary_cells.csv` equal the files of the 4 December check byte for byte.

## Files

| File | Contents |
|---|---|
| `out/eligible_survey.csv` | The 60 survey records that pass the design engine's filters: from 2009, with coordinates and an examined count, at points (coordinates rounded to three decimals) with at least 30 examined in all and a prevalence above 0 and below 1 |
| `out/screening.csv` | All cached records, the eligible records, their points, and the points removed for fewer than 30 examined, a prevalence of 0, or a prevalence of 1 |
| `out/site_denominators.csv` | For each of the 57 survey sites: its records, its records with the repeated assays of the same samples counted once, the examined count, and the examined count with upper age 15 or less |
| `out/nearest_neighbors.csv` | Each of the 57 frozen sites and its nearest neighbor, great-circle km on a sphere of radius 6,371 km |
| `out/gravity_top_pairs.csv` | The five site pairs with the largest gravity weight, examined_i × examined_j / max(km, 0.05)², and the share of each in the weight of all 1,596 pairs |
| `out/site_exposure_tilt.csv` | For the three site designs: mean saturated exposure, mean gravity flux, the SD across allocations of the noise-free treatment coefficient with no effect, and the number of allocations |
| `out/cluster_exposure_tilt.csv` | For the nine cluster pools: mean saturated exposure and the noise-free bias with no effect of the unadjusted and core-zone analyses, each allocation weighted as the pool samples it |
| `out/k8_complements.csv` | Each allocation of the pool at K = 8, its arm-swapped complement, their partitions, and whether the two use the same clusters |
| `out/variance_ratio.csv` | The exact latent variance ratio of the three site analyses for each site design at 10 and 50 km, and the rejection rate it implies for a nominal 5% test |
| `out/sharp_null_vs_approximation.csv` | Those ratios beside the simulated sharp-null rejection rates of `out/primary_cells.csv` |
| `out/cluster_geometry.csv` | The site-pair distances within the clusters of each retained partition, with its smallest and largest cluster |
| `out/composite_weights.csv` | The weights of the ten metrics of the composite |
| `out/primary_cells.csv` | The primary cells (ICC 0.05; c = 0 and 0.35), each with its source file and row, with the no-effect tilt removed |
| `out/summary.csv` | The single numbers the text reports from these files, each with its rule |
| `logs/` | The output of the two steps |

## Where the text's numbers come from

`out/summary.csv` gives each single number below with its rule.

| Numbers in the text | Files in `out/` | Rule |
|---|---|---|
| "median of 86"; site counts "from 34 to 1,400"; "10,281 examinations"; "9,283"; "at 44 sites"; "(47 records)"; "13,797 and 10,281"; "3,516 sample examinations twice" | `site_denominators.csv`, `summary.csv` | One denominator per site. Records of the same site with the same period, ages, and examined count report one set of samples under two assays and count once |
| "60 survey records in nine sources"; "60 records from nine sources"; "57 remaining sites"; "52 records"; "rapid diagnostic test in eight"; "At the three paired-assay sites" | `eligible_survey.csv`, `summary.csv` | Records, distinct sources, distinct sites, and methods; the paired-assay sites are the three sites of the source with both assays |
| "held 1,474", "113 were from", "gave 110 points", "removed 52 points", "one with a prevalence of 0", "no point had a prevalence of 1" | `screening.csv` | The counts at each filter |
| "5.89 km"; "within 1 km"; "within 3 km" | `nearest_neighbors.csv`, `summary.csv` | The median nearest-neighbor distance; the number of sites whose nearest neighbor is closer than 1 km and 3 km |
| "97.6% of the gravity weight"; "none more than 1.5 km"; "seven sites made up those pairs" | `gravity_top_pairs.csv`, `summary.csv` | The five pairs with the largest weight: their share of the weight of all pairs, their distances, and the sites they join |
| "40 allocations with the smallest sum"; "1,500 allocations, one quarter"; "all 6,000 allocations"; "0.0840"; "0.0133" | `site_exposure_tilt.csv`, `summary.csv` | The pool sizes of the three site designs; for the design selected for balance and low exposure, the SD of the noise-free coefficient and that SD divided by the square root of 40 |
| "five complementary pairs" | `k8_complements.csv`, `summary.csv` | Allocations at K = 8 whose complement uses different clusters, counted in pairs |
| "within the clusters at K = 8" (28 km); "Clusters held from two to 15 sites" | `cluster_geometry.csv`, `summary.csv` | The median distance within clusters over the partitions at K = 8; the smallest and largest cluster over all retained partitions |
| "metric with the largest weight" | `composite_weights.csv`, `summary.csv` | The number of metrics at the largest weight (one: d_vfe) |
| "0.994 to 1.088"; "1.262 to 2.312"; "below the approximation in all 12 cells" | `variance_ratio.csv`, `sharp_null_vs_approximation.csv`, `summary.csv` | The ratios of the unadjusted analysis and of the other two; the simulated sharp-null rate minus the approximation for the other two |
| Bias and RMSE with the tilt removed (rules below) | `primary_cells.csv` | Rows at c = 0.35 with an effect |

## Rules of `out/primary_cells.csv`

- `tilt` is the design's own noise-free bias with no effect: for the site designs, `null_drawn` of `../armswap_check/out/site_noisefree_null_and_flip.csv`; for the cluster pools, `out/cluster_exposure_tilt.csv`. It is zero at c = 0 and for the adjusted analysis, and missing for the eight partitions run as their own pools.
- `bc` = `bias` − `tilt`; `rc` = sqrt(`rmse`² − `bias`² + `bc`²).
- `rejected` = `n` × `reject`, rounded (the integer is recovered uniquely); `rate` = `rejected` / `n`; `pse` = sqrt(`rate` (1 − `rate`) / `n`); `bse` = sqrt((`rmse`² − `bias`²) / (`n` − 1)).

In the rows at c = 0.35 with an effect:

| Numbers in the text | Rows | Value |
|---|---|---|
| "0.272 to 0.284" (twice) | unadjusted site rows, designs SR and CR, all three variance structures | `bc` |
| "0.241 to 0.252"; "to 0.252." | unadjusted site rows, design CRR; the row with no shared variance | `bc` |
| "0.274 under simple randomization" | unadjusted site row, SR, no shared variance | `bc` |
| "0.241 to 0.284" | unadjusted site rows with shared variance | `bc` |
| "0.180 to 0.236" | core-zone site rows | `bc` |
| "0.094 to 0.129" (twice) | unadjusted rows of the nine cluster pools | `bc` |
| "0.107 to 0.129" | unadjusted cluster rows with shared variance, pools SR-cluster, SR-K8, and FULL | `bc` |
| "13.5% to 18.6%" | unadjusted rows of the nine cluster pools | \|`bc`\| × 100 / \|log 0.5\| |
| "0.285 to 0.312"; "0.279 against 0.285" | unadjusted site rows with no shared variance; the CRR row | `rc` |
| The largest unadjusted cluster RMSE and the smallest site RMSE under each variance structure | unadjusted cluster rows; all site rows | largest and smallest `rc` |
| "one of nine settings" | site rows, by design and variance structure | adjusted `rc` minus unadjusted `rc`; one of the nine is below zero |
| "within two Monte Carlo standard errors" | unadjusted site rows, SR and CR, by variance structure | \|`bc`(SR) − `bc`(CR)\| / sqrt(`bse`(SR)² + `bse`(CR)²), below two in all three |
| "The lowest cluster bias came from selection by the leakage metric alone" | unadjusted cluster rows, by variance structure | the row with the smallest `bc` is CC-cluster in all three |
