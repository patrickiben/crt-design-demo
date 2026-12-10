# Covariance-aware inference for the site design selected for balance and low exposure

Run `Rscript --vanilla reframe_runs/stronger_inference/compare.R production` from the package root. It loads the original site design and binomial outcome code, including its 57 sites, archived examined-count proxy, two latitude strata, and original 40 admissible allocations. Each simulated trial draws an allocation with the original probability of 1/40. The reference file is `production.csv`. Set `INFERENCE_OUT` to an existing different directory to keep a separate copy. The optional `benchmark` mode runs the same estimator on 1,000 sharp-null trials at 10 km. The native build used R 4.6.0 and lme4 2.0.1 as loaded by the original generator. This extension introduces no new package dependency.

## Models

The response at site i is log[(Y_i + 0.5)/(N_i − Y_i + 0.5)]. The ordinary mean model contains an intercept, assignment, stratum and baseline logit. The adjusted mean adds saturation s, assignment times s, and the exposure-weighted cross-arm baseline difference. Each method tests the treatment coefficient at 5% with a two-sided t reference using the residual degrees of freedom (53 and 50 for the two means). GLS estimates a residual scale from the whitened residuals.

- OLS uses the original independent, equal-variance working model.
- Diagonal GLS uses the site-specific diagonal of a first-order null covariance. This includes latent variance and approximate empirical-logit noise 1/[N_i p_i(1−p_i)] anchored at the archived site prevalence.
- Spatial GLS adds the known between-site covariance, half independently distributed across sites and half shared through the exponential function with its generating 10- or 50-km range. Its latent intracluster correlation is 0.05. This covariance is used at both contamination levels.
- Blend-aware spatial GLS also propagates the generating contamination operator H through the latent covariance, giving HΣHᵀ. The binomial working variances are evaluated at logistic(Hb), where b is the baseline-logit vector. Its weights do not use the simulated treatment effect or outcomes. At zero contamination this fit and the preceding spatial fit coincide. The small numerical jitter follows the deposited spatial generator.

The oracle knows the specified spatial parameters and, for the fourth method, the true contamination strength and exposure mapping. This is a sensitivity comparison on one fixed design pool. There is no estimation of spatial parameters and no validation of the spatial or contact model in a field trial. The binomial empirical-logit noise is approximated. The experiments directly sample the binomial outcomes and evaluate the resulting coverage, rejection and estimation errors.

## How to read the output

Each of the eight independently seeded conditions has 20,000 independent simulated trials. The two ranges, two strengths (0, 0.35) and two conditional log odds ratios (0, log 0.5) use the frozen original coordinates, counts and assignment probabilities. Within a trial all analyses use the same outcomes. A row identifies its mean model and working covariance. Coverage tests the generating target. Rejection tests zero. When both effect and contamination are zero, rejection is sharp-null size. At zero target and positive contamination it is a zero-target rejection probability.

The table gives the exposure-adjusted results. Each denominator is 20,000. At positive contamination, coverage and power below use the nonzero generating effect. Percentages display rounding of the integer counts.

| Outcome | 10 km, OLS | 10 km, blend-aware GLS | 50 km, OLS | 50 km, blend-aware GLS |
|---|---:|---:|---:|---:|
| Sharp-null rejections | 2,091 (10.46%) | 963 (4.82%) | 3,136 (15.68%) | 970 (4.85%) |
| Covered at positive contamination | 17,309 (86.55%) | 18,975 (94.88%) | 16,251 (81.26%) | 18,991 (94.96%) |
| Rejected at positive contamination | 14,376 (71.88%) | 12,430 (62.15%) | 14,260 (71.30%) | 12,830 (64.15%) |

The aggregates retain error moments, actual event counts, and counts of paired gains and losses against OLS. For a paired rate difference d with n trials and g gains plus l losses, MCSE is sqrt[(g + l − nd²)/{n(n−1)}]. Each rate has plug-in binomial MCSE. Sampling error concerns simulated trials conditional on the design and generating parameters. Exposure adjustment remains essential for estimating the target under interference. With the ordinary mean at positive contamination and the nonzero effect, the stronger spatial weighting gave coverage of 29.34% and 27.32% at 10 and 50 km.

At start-up the script verifies the seeded native generator on 24 combinations of allocation, covariance range, strength and effect. All site counts, saturations and exposure-weighted baseline terms must agree. Both unweighted fits agree with the native least-squares coefficients and interval bounds. Identity, diagonal and full-covariance transformations are independently cross-checked against R’s linear model fit.
