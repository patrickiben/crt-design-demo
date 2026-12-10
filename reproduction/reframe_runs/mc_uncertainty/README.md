# Monte Carlo uncertainty for the published simulations

The four CSV files under `out/` give Monte Carlo uncertainty for the reported bias, RMSE, coverage and rejection estimates. The independent unit is a simulated trial. For a fixed simulated design, let e denote the estimated coefficient minus the conditional log odds ratio and n the number of successful fits. The bias MCSE is sd(e)/sqrt(n). The delta-method RMSE MCSE is sd(e²)/(2 RMSE sqrt(n)). A fixed arm-label correction replaces e with the error after subtracting the deterministic tilt. A rate uses the recorded event count and successful-fit denominator. Its plug-in MCSE is sqrt(p(1-p)/n). At a zero or unit fraction, the counts still carry finite Monte Carlo uncertainty.

| File | How to find the setting |
|---|---|
| `primary_and_split_variance.csv` | Original CSV and one-based row index, fitting method, allocation pool, variance structure, contamination, treatment target and seed. The original primary site target cells use ICC 0.05. The adjusted historical split-variance models supply the alternative-effect RMSE in Supplement 4.4. |
| `split_variance_null.csv` | Original full-grid row and seed for Supplement 4.4 null rejection. Each stored four-decimal fraction has exactly one possible event count for its 1,500 successful fits. |
| `historical_sensitivities.csv` | Original producer, run, one-based simulation-call index, geography and design identifiers as applicable. Separate fields identify kernel, quantile retained, pool size and candidate seed. The two runs suffixed `_c0` regenerated the corresponding uncontaminated geography results. Each run may also compute other contaminations for its historical sensitivity sweep. The call index distinguishes repeated simulations of the same settings. |
| `finite_cluster.csv` | Original six-estimator diagnostic row and seed. The analyses compare tests on the same 4,000 trials within each scenario. |

The paired crossover uses independent batches of paired, antithetic trials with matched designs and contamination strengths. Its uncertainty is in `../crossover_check/design_performance.csv` and `../crossover_check/paired_comparisons.csv`. Exact cell counts for both zero-target-effect conditions are in `../zero_effect/rejections.csv`. Noise-free finite-pool calculations use their actual enumerated assignments. Between-design or between-seed ranges in the paper describe the observed spread across those settings. Component MCSEs concern repeated simulation at a fixed setting.

## Regeneration

Run these commands from the package root in its R environment. Choose a new writable scratch directory and a worker count suited to the host. Each grid cell retains its original seed. Grid replay checks every reported fitted bias, RMSE, coverage, rejection and successful-fit count against the archived source row at its recorded precision. The historical sensitivity replay saves the original simulated errors before the numerical summaries are rounded, and checks that the published result files rebuild byte for byte. Sentinel checks fail on a changed source value, an unexpected or incomplete grid, or an unmatched row.

```sh
scratch=$(mktemp -d)
for group in cluster-ladder cluster-c0 cluster-panel cluster-10 cluster-50 site-independent site-10 site-50 af44; do
  Rscript --vanilla reframe_runs/mc_uncertainty/replay_grid.R "$group" "$scratch/replicates" 2 || exit 1
done
for run in estimand_and_calibration_MAP cc_baseline_MAP objectives_oc_MAP sensitivity_MAP pool_seed_stability_MAP third_trial_cholera third_trial_cholera_c0 cc_baseline_cholera covid_directional covid_directional_c0 cc_baseline_covid; do
  Rscript --vanilla reframe_runs/mc_uncertainty/replay_legacy.R "$run" "$scratch/legacy" || exit 1
done
Rscript --vanilla reframe_runs/mc_uncertainty/replay_finite.R "$scratch/finite" 2
python3 reframe_runs/mc_uncertainty/assemble.py "$scratch" "$scratch/assembled"
```

The historical script uses full model fitting for Supplement 4.4. These checkpoint comparisons use the native archived results. The documented small Linux mixed-model differences are in `bmc_reproduction/af4_linux_results.csv`. The release-side verifier assesses their effect on the published table. Site least-squares and revised cluster analyses can skip the unused mixed-model fit. All their retained fitted summaries still have to match the source. Set `MCSE_FULL_SITE=1` to run the site's auxiliary optimizer as well.
