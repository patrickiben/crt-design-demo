# Runs added for the BMC Medical Research Methodology version

These scripts and outputs were made on 2026-12-02, 2026-12-04, 2026-12-05, and 2026-12-07 for the revised manuscript. They are added to a copy of the deposited package (v1.2.0, OSF project osf.io/xpa4s). The deposited scripts and results are unchanged; every file in this folder is new, under its own name.

## How to run

- The December 2 scripts run from this folder (`reframe_runs/`), except for the two scripts in `check/`, which run there. For the December 4 analyses, run `Rscript zero_effect/extract.R` and `Rscript additional_files_numbers/check_conditional_estimand.R` here. Run the crossover simulation from `crossover_check/` using its README.
- Set `PKG` to the package root (the folder above this one) and `CCR_CACHE` to `$PKG/cache`. `check3/neon_metrics_check.R` reads the package root from `P` instead.
- `step4/run_all.zsh` ran with two absolute paths: its `cd` line named the working folder where these runs were made, and its `CCR_CACHE` named the cache of the deposited package, which `cache/` here copies exactly. On 2026-12-02, after the runs, those two lines were replaced so that the script finds this folder and `$PKG/cache` from its own location; set `PKG` or `CCR_CACHE` to override. Nothing else in it changed.
- The simulation scripts copy their setup lines from the deposited scripts and keep the deposited seeds. Before its new cells ran, each of steps 1 to 3 reproduced eight deposited cells (step 2 also four site cells) with a largest difference of 0.0000 (`out/reproduction_check.txt`), and step 4 reproduced every earlier column of every cell exactly (`out/log_run_all.txt`).
- Each run wrote a log (`out/log_*.txt`). A prediction, and from step 2 on a rule, was written before each of steps 1 to 4 and the mass check (`out/PREDICTION*_before_run.txt`).

## What each folder holds

- **`step1/`.** The cluster rows with all between-site variance at the site, as in the site rows (the deposited cluster script split it between cluster and site). Script `icc_objectives_step1.R`; its changes from the deposited `PROPOSED_icc_objectives_MAP.R` are in `CHANGES.diff`. 72 cluster cells at 1,500 replicates. `ladder_compare.R` sets the site and cluster rows side by side.
- **`step2/`.** Half of the between-site variance shared across space, with correlation exp(−distance / range) at ranges of 10 and 50 km, for the site rows (`icc_site_step2.R`, 1,000 replicates) and the cluster rows (`icc_objectives_step2.R`, 1,500 replicates). Also the calibration detail, a check of the simulated field, and the site spacing used to choose the ranges.
- **`step3/`.** The cluster cells with no contamination (run A) and the panel: each of the eight partitions as its own pool (run B). `crossover_all_structures.R` computes the contamination strength above which whole clusters have the lower RMSE.
- **`step4/`.** Cluster ANCOVA beside the deposited two-stage cluster analysis, on all 316 cluster cells of steps 1 to 3. Every earlier column reproduced exactly (`out/log_run_all.txt`). `ladder_tables_step4.R` builds the ladder and calibration tables, and `compare_step4.R` compares the two analyses.
- **`check/`.** Mean exposure by design and a rough check of the gravity mass (`float_check_mass_weighting.R`, which sources lines 1 to 100 of the deposited engine, unchanged, as `engine_head_lines_1_100.R`), the deposited ladder cells, and the closest site pairs.
- **`check2/`.** Noise-free bias by design and partition, the mass check with the two-stage analysis (section M), and the replicates in which each analysis returned a result (`progress_check.R`). Two more files were first made by commands typed in the shell; those commands are saved as `data_facts_for_background.R` (the data facts quoted in Methods) and `boundary_censored_cluster_replicates.R`, and each reproduces its output byte for byte.
- **`check3/`.** Recomputations of claims from a review of the revision plan:
  - `neon_claims_check.R`: four cluster analyses on the same seeds, and the exact variance ratios of the site-level analyses under shared variance;
  - `neon_df_check.R`: two more cluster analyses, which separate the two faults of the two-stage analysis;
  - `neon_metrics_check.R`: the site geometry, the gravity flux, and the defects of the ten-metric composite.
- **`mass_check_ancova/`.** The mass check (equal masses, and the examined counts shuffled among sites 20 times) with cluster ANCOVA, beside the two-stage version, which it reproduces exactly.
- **`results_numbers/`.** Added for the Results section: the site rows read from their files, the ranges quoted in the text, the mean exposure of each design (no simulation), the Monte Carlo standard errors in the table captions, and the cluster rows and the panel read straight from the step 4 files. Its output here equals, byte for byte, the run in the working folder.
- **`armswap_check/`.** Added after the Results draft, to test whether the composite pool's low bias came from its arm labels (the claims were written before each run, in `out/CLAIMS_TO_TEST_*`). No simulation.
  - `armswap_check.R`: for each cluster pool, how many allocations have their arm-swapped complement in the pool, the baseline tilt between the arms, and noise-free cluster ANCOVA with the arm labels as drawn and assigned by a fair coin; the simulated bias with no effect, read from the step 4 files; and the cluster bias, crossover, RMSE, and power gaps with the artifact subtracted.
  - `armswap_mass_check.R`: the mass check with the arm labels assigned by a fair coin, and the range of the unadjusted cluster RMSE with the artifact subtracted.
  - `armswap_metric_check.R`: which of the ten stored metrics (`cache/ds_results.rds`) differ between a $K = 8$ allocation and its complement; and, for the three site designs, the baseline tilt and noise-free bias with no effect.
  - `armswap_site_check.R`: the site designs with their arm labels flipped; the site rows, the earlier crossover approximation, the RMSE comparison, and the mass check with each site pool's no-effect bias subtracted.
  - `armswap_site_numbers.R`: the corrected site rows at full digits, the exposure-adjusted RMSE against the corrected unadjusted RMSE by design, and the spread of the tilt across the 40 allocations selected for balance and low exposure.
  - All outputs here equal the runs in the working folder, except the elapsed-time progress lines of `armswap_mass_check.R`.
- **`additional_files_numbers/`.** Added for Additional file 1. `af1_numbers.R` applies the design engine's filters to the cached survey records and lists the nine sources and the records that report one survey twice; assembles the arm-label tilt of all twelve pools from the `armswap_check` outputs and the simulated files, and compares the simulated and noise-free bias with no effect; reads the simulated Type I errors of the site analyses; and writes the rows of Tables 1.1 to 1.3 of Additional file 1 (`out/af1_table_1_*.tex`), which that file reads unchanged. `af2_numbers.R`, added for Additional file 3, tests on noise-free logits why the two-stage analysis is biased without contamination (its predictions were written first, in `CLAIMS_TO_TEST_af2_before_run.txt`) and writes the rows of Tables 3.1 to 3.5 from the step 4 and `check3` files. `af3_numbers.R`, added for Additional file 2, reads the deposited cache and recomputes, with the engine's own weighting function, the candidate partitions and allocations, the covariate and metric weights, the defects of the ten-metric composite (among them that the Variational Free Energy metric takes one value per partition), the leave-one-out and equal-weight checks, and the metrics and arms of the allocation with the highest score; it writes the rows of Tables 2.1 to 2.6, and its claims were written first, in `CLAIMS_TO_TEST_af3_before_run.txt`. `af4_tilt.R`, added for Additional file 4, regenerates every pool of the deposited runs with no between-site variance from its own seed and setup lines and computes, for the deposited binomial analysis, each pool's noise-free bias with and without an effect and with the arm labels assigned by a fair coin (its claims were written first, in `CLAIMS_TO_TEST_af4_before_run.txt`, and its verdicts are in `RESULTS_af4_tilt_verdicts.txt`). `af4_numbers.R` then writes the rows of Tables 4.1 to 4.10 from the deposited files, the mass-check outputs, and `out/af4_tilt_by_pool.csv`, with the Monte Carlo standard errors quoted in Additional file 4. No simulation. The outputs here equal, byte for byte, the runs in the working folder. On 2026-12-02, Additional files 2 and 3 were renumbered so that the main text cites the additional files in order; the scripts and outputs kept their names, so the prefix `af2` belongs to Additional file 3 (the two-stage cluster analysis; its Table 3.k is read from `out/af2_table_2_k.tex`) and the prefix `af3` to Additional file 2 (the design engine; its Table 2.k is read from `out/af3_table_3_k.tex`).

## December 4 analyses

The conditional estimand check integrates the site-specific probabilities at the 57 frozen baselines. The zero-effect extraction recovers rejection counts and successful-fit denominators from the original design pools. The direct crossover experiment evaluates both treatment labelings of each sampled allocation and both binomial denominator definitions. Its grid-point results and Monte Carlo brackets supersede the earlier fixed-variance crossover approximation in the main text.

## December 5 and 7 analyses

The searched site design of `stronger_designs/` was rebuilt from seven more random candidate sets, with the cluster pools as published, and in the eight rebuilt catalogs of `seed_stability/`, with each catalog's own cluster pools; the 16 searched designs were calibrated as in `stronger_designs/calibration/`. The direct crossover comparison was rerun with selection for balance alone as a third site design. Their guides are `stronger_designs/candidate_spread/README.md` and `crossover_check/with_balance_only/README.md`. The numbers of the text that come from the survey records, the site geography, and the design tables, and the primary cells with the no-effect tilt removed, first computed for a check of the text on December 4, are computed in `design_survey_numbers/`; its README maps each number to its file and rule.

## Where the manuscript's numbers come from

| Numbers | Producer |
|---|---|
| Conditional effect and equal-site or examined-count-weighted marginal effects | `additional_files_numbers/check_conditional_estimand.R` and `additional_files_numbers/out/conditional_estimand.csv` |
| Rejections when the target is zero at both contamination strengths, including successful-fit denominators, source rows, and Additional file 1 tables | `zero_effect/extract.R` and `zero_effect/rejections.csv` |
| Direct crossover, paired-assay and original summed counts, simultaneous Monte Carlo brackets and supplementary table | `crossover_check/README.md`, `crossing_brackets.csv`, `crossing_ranges.csv`, and `denominator_sensitivity.csv` in that folder |
| Empirical Monte Carlo errors of bias, RMSE, coverage and rejection for the original study and its sensitivity analyses | `mc_uncertainty/README.md` and the four result CSVs in `mc_uncertainty/out/` |
| Rejection under exact assignment tests, conditional partition tests and wild bootstrap; paired intervals versus model ANCOVA | [Finite-pool calibration and reproduction commands](g4_calibration/README.md) |
| Crossover when three baseline proxies or their gravity masses change separately and jointly | [Paired-assay input sensitivity](input_sensitivity/README.md) |
| Crossover and admissible partitions after omitting six records with uncertain coordinates and rebuilding the 54-location design | [Geographic sensitivity](geography_sensitivity/README.md) |
| Variation across eight fresh candidate catalogues, fitted operating characteristics and crossover ranges | [Design-seed sensitivity](seed_stability/README.md) |
| Local site-allocation search, fair-label support, all nine cluster comparators and contamination-strength crossovers | [Stronger site-design comparisons](stronger_designs/README.md) |
| Co-assignment, variance, sharp-null tests, contaminated zero-target rejection and interval coverage for the optimized site design | [Optimized site inference](stronger_designs/calibration/README.md) |
| The searched site design on eight candidate sets and in eight rebuilt catalogs: Table 1.5 of Additional file 1, the crossings, the two simpler selections, and the calibration of the 16 searched designs | [Candidate sets and rebuilt catalogs](stronger_designs/candidate_spread/README.md) |
| Direct crossover with selection for balance alone as a third site design | [Selection for balance alone](crossover_check/with_balance_only/README.md) |
| The survey denominators, screening counts, and records counted twice; the nearest neighbors and the heaviest gravity pairs; the site pool sizes, variance ratios, complementary pairs at $K = 8$, cluster sizes, and metric weights; and the primary cells with the no-effect tilt removed, from which the Results ranges come | [Survey, geography, and design numbers](design_survey_numbers/README.md) |
| Stronger site design and cluster comparisons under four generating kernels | [Outcome-kernel sensitivity](stronger_kernel/README.md) |
| Covariance-aware site analyses using the original 40 balance-and-low-exposure allocations | [Site inference sensitivity](stronger_inference/README.md) |
| Cluster rows under every variance structure: bias, RMSE, coverage, power, Type I error | `step4/out/step4_cluster_*.csv`, from `step4/icc_objectives_step4.R`; tables in `step4/out/ladder_tables_step4_output.txt` |
| Site rows with no shared variance | deposited `supporting/PROPOSED_icc_site_MAP.csv` |
| Site rows with shared variance at 10 and 50 km | `step2/out/step2_site_spatial_*.csv` |
| Cluster ANCOVA against the two-stage analysis; the panel; the initial analytical crossover approximation | `step4/out/compare_step4_output.txt` |
| Variance ratios of the site-level analyses under shared variance | `check3/neon_claims_check_output.txt` |
| The two faults of the two-stage analysis | `check3/neon_df_check_output.txt` |
| Site geometry, gravity flux, and the composite's defects | `check3/neon_metrics_check_output.txt` |
| Mean exposure by design | `check/float_check_output.txt` |
| The mass check, with the arm labels as drawn | `mass_check_ancova/out/mass_check_ancova_output.txt` |
| The composite's arm-label artifact; the cluster bias range, initial crossover approximation, RMSE comparison, and power gaps with it subtracted (Results) | `armswap_check/out/armswap_check_output.txt` |
| The mass check with the arm labels assigned by a fair coin (Results, Robustness); the range of the unadjusted cluster RMSE with the artifact subtracted | `armswap_check/out/armswap_mass_check_output.txt` |
| The four bootstrap metrics and the three that differ under an arm swap (Results); the site pools' tilt (Results, Discussion) | `armswap_check/out/armswap_metric_check_output.txt` |
| Site rows with the tilt removed; the earlier crossover approximation, the RMSE comparison, and the mass check with every pool's tilt removed (abstract, Results, Discussion) | `armswap_check/out/armswap_site_check_output.txt` and, at full digits, `armswap_check/out/armswap_site_numbers_output.txt` |
| Mean exposure by design (Table 1), the site rows and ranges quoted in Results, the Monte Carlo standard errors of the Results tables, and the panel table | `results_numbers/results_numbers_output.txt` |
| Additional file 1: the survey sources and the records counted twice (Section 1, Table 1.1), the simulated Type I errors beside the variance ratios (Table 1.2), and the tilt of every pool with the simulated against the noise-free bias (Table 1.3) | `additional_files_numbers/out/af1_numbers_output.txt`; table rows in `additional_files_numbers/out/af1_table_1_*.tex` |
| Additional file 2: the candidate partitions, the weights, the defects of the composite, the leave-one-out and equal-weight checks, and the allocation with the highest score (Tables 2.1 to 2.6) | `additional_files_numbers/out/af3_numbers_output.txt`; table rows in `additional_files_numbers/out/af3_table_3_*.tex` |
| Additional file 3: the noise-free bias of the two-stage analysis without contamination, and the rows of Tables 3.1 to 3.5 | `additional_files_numbers/out/af2_numbers_output.txt`; table rows in `additional_files_numbers/out/af2_table_2_*.tex` |
| Additional file 4: the runs with no between-site variance with each pool's tilt removed, the analysis adjusted for exposure on whole clusters with between-cluster variance, the kernels, fraction excluded, pool size, candidate sets, Yemen, Louisiana, and the gravity mass (Tables 4.1 to 4.10) | `additional_files_numbers/out/af4_numbers_output.txt` and `additional_files_numbers/out/af4_tilt_output.txt`; table rows in `additional_files_numbers/out/af4_table_4_*.tex` |
| Kernel misspecification; the Yemen and Louisiana geographies, as simulated (Results, Robustness) | deposited `supporting/PROPOSED_sensitivity_kernel_MAP.csv`, `supporting/PROPOSED_third_trial_oc.csv`, and `supporting/PROPOSED_covid_directional_oc.csv` |

## Not included

The working notes of the revision (the plan and its earlier versions, the drafts, and the reviews of the plan) are not part of the package.

## Checksums

In the overlaid reviewer release, `reframe_runs/MANIFEST_sha256.txt` covers every delivered file under `reframe_runs/` except that manifest itself. Its paths are relative to this directory. The package-root manifest covers the complete overlaid release.

The Additional file 2 denominator-floor sensitivity is in `score_floor/`. Its guide gives the command for `score_floor/compute.R`. It matches the historical scores before comparing the new pool membership.
