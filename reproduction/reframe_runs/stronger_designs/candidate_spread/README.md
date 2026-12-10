# The searched site design on other candidate sets and in rebuilt design catalogs

These scripts and outputs were added on 5 and 7 December 2026, after the 4 December version of this folder. They test whether the results for the searched site design (`local_search` in `../stronger.R` and `../all_pools.R`) depend on the one random set of 6,000 candidate assignments that its search started from. Additional file 1 reports them in Table 1.5 and in the paragraphs "Simpler site selections", "Other candidate sets", "Rebuilt catalogs", and "Other candidate sets and rebuilt catalogs". The direct comparison rerun with selection for balance alone is in `../../crossover_check/with_balance_only/`, and `run_all.zsh` here runs it too.

## How to run

From `reframe_runs/`, run `zsh stronger_designs/candidate_spread/run_all.zsh`, or give the path to `run_all.zsh` from any other folder. It runs at most four R worker processes at once, prints a time stamp at each step, and writes the log of each step to `logs/`; the crossover rerun writes its two logs to `../../crossover_check/with_balance_only/`. The six scripts that read package files (`replicate.R`, `crossings_redraw.R`, `partB_fresh.R`, `partB_crossings.R`, `build_designs.R`, and `calib_by_set.R`) find the package root from their own location; the others take their folders on the command line, relative to this folder, as `run_all.zsh` gives them. Nothing is written outside this folder and `../../crossover_check/with_balance_only/`.

The scripts need zsh; R with the Rcpp, jsonlite, and lme4 packages (lme4 is loaded by the setup lines of `../../step2/icc_site_step2.R` and `../../step4/icc_objectives_step4.R`, which the scripts reuse); a C++ compiler; and Python 3.9 or later with its standard library only. The parallel steps fork worker processes, so they need macOS or Linux. The run of 7 December 2026 used R 4.6.0, Rcpp 1.1.1.1.1, jsonlite 2.0.0, lme4 2.0.1, Apple clang 21.0.0, and Python 3.14.7 under macOS 27.0.1, on an Apple M4 Max with 16 cores and 64 GiB of memory, and took 14 minutes 14 seconds: five minutes 18 seconds and five minutes 22 seconds for the two grid runs, about one minute each for the two runs at c = 0.35, and under one minute for each other step. Four scripts (`replicate.R`, `crossings_redraw.R`, `partB_fresh.R`, and `partB_crossings.R`) stop if one top-level step, in practice the simulation loop, runs longer than 25 minutes; `build_designs.R` stops after 15 minutes and `calib_by_set.R` after 30 (`setTimeLimit`). On a slower machine, raise these limits; they do not affect any result. Every simulation has fixed seeds, so a rerun on the same platform, with the software named above, reproduces the outputs below, except the timings in the logs. The number of workers does not change them, because each batch sets its own seed. On another platform, the last digits can change. A rerun on 7 December 2026 under Linux (aarch64, R 4.6.0 with OpenBLAS, Python 3.12.3) changed 45 of the data files in Additional file 6 by at most 2e-13 in absolute value and 2.3e-11 in relative value, so every value still agreed to six significant digits; the SHA-256 sums that the operand files record for their inputs changed with them.

`check_calibration_control.zsh` runs `calib_by_set.R` on the published allocation table with no seed offset, in a temporary folder, and checks that it reproduces `rates.csv`, `latent_variance.csv`, `geometry.csv`, and `table.tex` of `../calibration/` byte for byte, as it did with the software named above. Another R build or BLAS can change the last digits.

## Two kinds of redraw

- **Eight candidate sets, with the cluster pools as published.** Candidate seeds 20260610 (the original set), 101, 202, 303, 404, 505, 606, and 707. In each set, the 40 starts are chosen by the original rule for balance and low exposure (`../stronger.R`, line 32), and `../search.cpp` searches from them, as `../stronger.R` does. The nine cluster pools are the published ones.
- **Eight rebuilt design catalogs.** The catalogs of `../../seed_stability/`, in which the site and cluster procedures were both rebuilt with new seeds (`get_inputs(i)` in `../../seed_stability/inputs.R`). The 40 starts are each catalog's selection for balance and low exposure, and the nine cluster pools are that catalog's.

## Scripts and outputs, in running order

In the seeds below, k is the candidate set or catalog (1 to 8), s the variance structure (1 independent, 2 shared at 10 km, 3 shared at 50 km), and b the batch.

| Script | What it does | Writes |
|---|---|---|
| `replicate.R` | The searched design in each candidate set against the nine published pools at c = 0.35, with 400 batches of 200 fair-label replicate pairs per set and structure; outcome seeds 55000000 + 100000k + 1000s + b | `candidate_sets/rep_build.csv`, `candidate_sets/rep_batches.csv.gz` |
| `crossings_redraw.R` | The same designs on the 29-strength grid of `../all_pools.R`, with 100 batches of 200; seeds 77000000 + 100000k + 1000s + b | `candidate_sets/crossing_batches.csv.gz` |
| `crossings_summary.R` | The crossing rule of `../summarise_grid.R` for the 216 comparisons (eight sets, three structures, nine pools), and the comparisons at c = 0.35 | `candidate_sets/crossings_by_catalog.csv`, `moderate_by_catalog.csv`, and `crossings_summary.json` |
| `spread_table.R` | For each set and structure: the searched design's noise-free bias and mean saturated exposure, its RMSE minus the smallest cluster RMSE at c = 0.35 with the paired MCSE, and its range of crossings | `spread_table.csv`, `spread_operands.json`, and `table.tex` (the rows of Table 1.5) |
| `make_operands.py`, `simpler_rules_operands.py`, `trend_check.py` | The numbers of the text at full digits: the crossings, the two simpler selections of `../stronger.R` (read from `../direct_results.csv` and `../candidate_search.csv`), and the rank correlation of bias with the crossings | `crossings_operands.json`, `simpler_rules_operands.json`, `trend_check.json` |
| `partB_fresh.R`, `summ_fresh.R` | The searched design in each rebuilt catalog against that catalog's nine pools at c = 0.35, with 400 batches of 200; seeds 95000000 + 100000k + 1000s + b | `rebuilt_catalogs/partB_fresh_build.csv`, `partB_fresh_batches.csv.gz`, `partB_fresh_per_catalogue.csv`, `partB_fresh_spread.csv`, and `partB_fresh_all_nine.csv` |
| `partB_crossings.R`, `partB_crossings_summary.R` | The same on the 29-strength grid, with 100 batches of 200; seeds 97000000 + 100000k + 1000s + b | `rebuilt_catalogs/partB_crossings_build.csv`, `crossing_batches.csv.gz`, `crossings_by_catalog.csv`, `moderate_by_catalog.csv`, and `crossings_summary.json` |
| `build_designs.R` | The 16 searched designs as allocation tables in the format of `../grid/site_allocations.csv` | `designs/<design>_site_allocations.csv`, `build_A.csv`, `build_B.csv`, and `designs.rds` |
| `calib_by_set.R` | The calibration of `../calibration/run.R`, with 100,000 trials per cell, for the 15 designs other than the original, whose calibration is `../calibration/` itself. Each design adds its own offset to the seeds of `run.R`: 1000 to 7000 for the candidate sets 101 to 707, and 11000 to 18000 for catalogs 1 to 8 | `calibration/<design>/rates.csv`, `latent_variance.csv`, `geometry.csv`, and `table.tex` |
| `summarize_open_items.py`, `make_open_item_operands.py` | A printed summary of the 7 December runs, and the numbers of the text at full digits | `OPEN_ITEMS_RESULTS.json`, `open_items_operands.json` |

The designs are named `A_<candidate seed>` for the candidate sets and `B_cat<k>` for the rebuilt catalogs. `calib_by_set.R` is a variant of `../calibration/run.R`: it reads the allocation table and the seed offset from the command line, allows a start or search result that occurs twice (two rows of probability 1/80), and stops if a step runs longer than 30 minutes. Every change from `run.R` is in `calib_by_set.R.diff`.

## Batch files not in Additional file 6

Four of the outputs above, 34,009,264 bytes in all, are left out of the journal's Additional file 6 for size; the files that the numbers in the text come from (below) are included. `run_all.zsh` writes the four files again. Two runs on 7 December 2026, with the software named above, wrote them byte for byte the same, so a new copy can be checked against these SHA-256 sums. `crossings_summary.R`, `spread_table.R`, `summ_fresh.R`, `partB_crossings_summary.R`, and `make_open_item_operands.py` read them, so rerun those through `run_all.zsh`, which writes each of the four files before the scripts that read it.

| File | Bytes | SHA-256 |
|---|---|---|
| `candidate_sets/rep_batches.csv.gz` | 2,066,390 | `0859628d60fca856591eb39c74a7d60b4fbfc4f44eeca7beff98713f8dfd73d4` |
| `candidate_sets/crossing_batches.csv.gz` | 14,989,126 | `88616052b9e9bc0184319b2e905ae8329a91e28112e6f22a3b2f790b3bc2437c` |
| `rebuilt_catalogs/partB_fresh_batches.csv.gz` | 2,060,060 | `63d8779b146fe9cf674c2a00ffb8c09dbe6d2e00cbd94ee7e6f9047622c4e248` |
| `rebuilt_catalogs/crossing_batches.csv.gz` | 14,893,688 | `9a5ceb2c2f276a7a0abe2e5c126660f09330b7769e6bd696f2744366e9cc68c6` |

## Checks inside the scripts

- `replicate.R`, `crossings_redraw.R`, and `build_designs.R` stop unless the 40 starts of the original candidate set are the published selection for balance and low exposure.
- Every search stops unless each result has no higher mean saturated exposure and no higher imbalance than its start, with the same arm counts in each stratum.
- `build_designs.R` stops unless its 16 builds match those of `replicate.R` and `partB_fresh.R` (the same number of distinct allocations, and bias, exposure, and balance within 1e-12), and unless the `raw` and `local_search` rows of its table for the original set equal those of `../grid/site_allocations.csv`, row for row.
- `crossings_summary.R` and `partB_crossings_summary.R` check every seed and every cell count. `spread_table.R` stops unless all 216 comparisons of the candidate sets changed sign once, and compares the original set's crossings with `../grid/crossings.csv`.
- `make_open_item_operands.py` checks the counts it reads: 100,000 trials in each of the nine cells of every calibration, 27 comparisons per site design in the rerun with selection for balance alone, each with one sign change and a single change from negative to positive among the grid points its simultaneous intervals resolve, and 216 comparisons per site design in the design-seed runs.

## Where the numbers in the text come from

| Numbers | File |
|---|---|
| Table 1.5 | `table.tex`, written by `spread_table.R` from `spread_table.csv`; no number is typed in the TeX |
| The candidate sets at c = 0.35: below all nine pools in six of eight sets at 10 km, all eight at 50 km, and six with independent risks; the between-set standard deviation and the mean MCSE | `spread_operands.json` |
| The crossings across the candidate sets (0.31 to 0.98), the comparisons not resolved up to c = 1, the grid run's counts, and the original set rerun with new outcome draws | `crossings_operands.json` |
| Sets with less bias crossed later | `trend_check.json` |
| The two simpler selections | `simpler_rules_operands.json` |
| The rebuilt catalogs at c = 0.35 and on the grid; the calibration over the 16 searched designs; the rerun with selection for balance alone; balance-only selection in the design-seed runs of `../../seed_stability/`; the margins of the candidate sets and rebuilt catalogs in paired MCSEs, and the crossings above 0.8; and, added in the second repair round, the grid run's comparisons at c = 0.35 in the rebuilt catalogs (`rebuilt_catalogs/moderate_by_catalog.csv`), the rebuilt catalog that failed at 10 km, the candidate sets that favored a cluster pool with independent risks, and the original set's estimated biases at 0.35 on the grid (`../grid/performance.csv`) | `open_items_operands.json`, whose `sources` field gives the SHA-256 of every file it read |

`logs/crossings_summary.log` and `logs/summarize_open_items.log` print the same results for reading.

## Not included

The quality-control notes behind these runs, two earlier runs of 100 batches with which they were compared, and a replay of `../../crossover_check/run.R` with three workers (which reproduced the files listed in `../../crossover_check/replay_expected.sha256`) are not part of the package.
