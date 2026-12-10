# Cross-arm weight-sum floor in the historical design score

This check uses Uganda’s frozen inputs, the original six cluster resamples per metric and allocation, and the actual deposited label sequence. It recomputes the 1,000 reference profiles, the 344 scored candidate rows, and the 331 distinct assignment rankings. The historical composite uses the larger of the cross-arm weight sum and 0.000001 in each weighted prevalence calculation. The alternate calculation divides by the actual sum and keeps the separate guard in the 10-km to 2-km ratio. It recomputes both affected null reference distributions, the ten composite weights, and the final ranking. All other metric inputs stay at their deposited values. The separate [outcome comparison](outcomes_README.md) evaluates the two pools at the two simulated contamination strengths.

For the deposited leader, the as-built and alternate Contamination AUCs were 121.20027 and 112.64460 percentage-point kilometers. Their Spatial Mixing ratios were 6.38117 and 0.76814. The pools shared 31 of the 40 assignments. The old leader ranked second in the alternate pool. The alternate leader originally ranked fourth.

`original_floor.json` gives these results, the original-score comparison, the mass and flux guards, and the two weight vectors. `paired_actual_profiles.csv` contains the two metrics under each formula for every reference and candidate row in generation order. `actual_floor_hits.csv` gives the numbers of site-level weight sums below the guard at each radius, separately in the reference and candidate resamples. `pool_membership.csv` lists the exact 40 treated-site assignments per pool, in rank order, along with the original 344-row candidate index and partition. These rows in the floor-count file count sampled site copies and include resamples with both arms represented.

Run in the extended archive overlaid on the primary archive using the documented R 4.6.0 environment, Rcpp and its C++ toolchain. From the package root run the lines below. The directory argument can be any existing scratch directory.

```sh
mkdir -p score-floor-repeat
Rscript --vanilla reframe_runs/score_floor/compute.R . score-floor-repeat
```

The program authenticates the 344 original candidate identities, both historical metric columns, their gains, their composite scores, and the ordered 40-member historical pool before writing the paired comparison. It reads the original producer, MAP and elevation inputs, design cache, and the recorded native partition labels from the base release. Floating values can vary at machine precision. The unmodified program historically used a numeric cluster numbering for the seeded resamples. This check verifies physical membership, restores the archived within-stratum numbering, audits the finished candidates against the deposited archive, and exits on a changed sequence.
