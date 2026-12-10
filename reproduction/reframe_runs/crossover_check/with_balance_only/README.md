# Direct comparison with selection for balance alone added

Added on 7 December 2026. `run_with_CR.R` reruns the direct comparison of `../run.R` with a third site design: selection for balance alone (`CR_pool` of `../../step2/icc_site_step2.R`, the quarter of the 6,000 candidate allocations with the best balance), added after the nine cluster pools. Everything else is as in `../run.R`, seeds included. Because a design was added, the random draws of every design differ from those of the published run. `summarise_with_CR.R` is `../summarise.R` for three site designs, so its simultaneous intervals cover 2,754 contrasts instead of 1,836. Every change from the two published scripts is in `run_with_CR.R.diff` and `summarise_with_CR.R.diff`. Additional file 1 reports the results in the paragraph "Selection for balance alone", and the main text in its Results.

## How to run

From `crossover_check/`, the folder above this one, as `run.R` is run:

```
Rscript --vanilla with_balance_only/run_with_CR.R production 200 100 3
Rscript --vanilla with_balance_only/summarise_with_CR.R production
gzip -n with_balance_only/production_batches_with_CR.csv
```

`../../stronger_designs/candidate_spread/run_all.zsh` runs these three lines, with `gzip -n -f` and with their output in `run_with_CR.log` and `summarise_with_CR.log`. On 7 December 2026 they took 43 seconds with three workers, with the software and machine named in `../../stronger_designs/candidate_spread/README.md`. The batch seeds do not depend on the number of workers (see `../README.md`).

## Files

| File | Contents |
|---|---|
| `production_batches_with_CR.csv.gz` | Batch MSEs and mean errors of the three site designs and nine cluster pools, for every structure, denominator, and strength |
| `with_CR_design_performance.csv` | Bias, RMSE, and their Monte Carlo errors by design |
| `with_CR_paired_comparisons.csv` | Site minus cluster MSE differences, with pointwise and simultaneous 95% intervals |
| `with_CR_crossing_brackets.csv` and `with_CR_crossing_ranges.csv` | Sign changes, descriptive crossings, and brackets resolved by the simultaneous intervals; the ranges by structure and site design |
| `with_CR_crossover_ranges_table.tex` | The rows of `../crossover_ranges_table.tex`, with a column for selection for balance alone |
| `run_with_CR.log` and `summarise_with_CR.log` | The logs of the run |
