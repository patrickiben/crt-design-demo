# Sensitivity to excluding six survey records at three uncertain coordinates

Removing only the six records attributed to Nsobya at three archived coordinates leaves 54 locations, 6,765 examinations and 27 sites in each recomputed latitude stratum. All three separately sourced Wanzirah records remain. The same conditional within-site generating log odds ratio, log(0.5), defines the target on this reduced finite population. Geometry, original-count gravity masses, allocation pools, spatial covariance matrices and the populations summarized in site and cluster regressions change together. No alternative locations are imputed.

## Reproduction

From the reviewer package root with the locked native dependencies, run the commands below. GEO54_OUT can point to a separate writable results directory. The refitted membership file partition_labels_54.csv lives beside the scripts and preserves seeded cluster numbering across builds. Each run refits all partitions and checks their complete within-stratum membership before matching labels. A physical partition difference stops the analysis.

```sh
Rscript --vanilla reframe_runs/geography_sensitivity/build_design.R 54 qualify
Rscript --vanilla reframe_runs/geography_sensitivity/build_design.R 57 qualify
Rscript --vanilla reframe_runs/geography_sensitivity/simulate.R 57 benchmark 4 30 3
Rscript --vanilla reframe_runs/geography_sensitivity/build_design.R 54 production
Rscript --vanilla reframe_runs/geography_sensitivity/simulate.R 54 benchmark 4 30 3
Rscript --vanilla reframe_runs/geography_sensitivity/simulate.R 54 production 100 200 6
Rscript --vanilla reframe_runs/geography_sensitivity/summarise.R
```

Production uses 100 independent batches of 200 paired allocations per variance structure. Both arm labels receive equal weight. The design comparisons share a baseline field within each draw. The 54-site simulation uses separate seeds from the 57-site control. All binomial outcomes are newly drawn, and all counts are identical for the two internal denominator slots on these 54 sites. Exactly one count setting is retained. Every orientation-specific treatment contrast is checked for identifiability and representative estimates are compared with direct R regressions. The grid covers 0 to 0.40 in steps of 0.025. Read the simultaneous signs from the paired squared-error differences, whose signs equal RMSE differences. The separate primary 57-location experiment is in reframe_runs/crossover_check.

The design rebuild runs the native 1,000 null draws and the original 50-split cap. A sole surviving 12-cluster partition and two eight-cluster partitions produced 122 allocations. There are 15 method-by-size searches. Reported search failures refer to the 80-attempt cap with fixed random seeds. The all-pairs geometry remains concentrated, with 98.7% of unordered gravity weight in five pairs.

The 54 comparisons all favor sites at zero strength and all favor clusters at 0.35 under simultaneous Monte Carlo intervals. Estimated transitions fall between 0.109 and 0.240. The selected low-flux cluster pool has no uniform advantage over the other cluster pools in this scenario.

| Output | Content |
|---|---|
| build54/coordinates.csv | Original frozen site identifiers, new analysis indices and retained baselines |
| build54/partition_feasibility.csv and partition_attempts.csv | All 15 search dispositions and per-stratum attempt results |
| build54/refitted_partitions.csv and composite_weights.csv | Independently refitted memberships and recomputed metric weights |
| pools54.csv and the two membership files | Allowed design pools, allocation identities and selection probabilities or membership flags |
| production54_batches.csv.gz | Paired mean squared errors and signed errors by design, strength, structure, seed and batch |
| design_performance.csv and paired_comparisons.csv | Cell bias/RMSE, simulation errors, paired differences and pointwise/simultaneous limits |
| crossing_brackets.csv and crossing_ranges.csv | Full sign sequences, resolved grid brackets and descriptive linear interpolants |
| crossing_geography_comparisons.csv | Named-pool change in interpolant relative to the published 57-site paired-assay-once setting with independent-run MCSE |
| cluster_bias_ordering.csv | All eight paired differences versus the leakage-only pool at c = 0.35 in each variance structure, with simultaneous 95% Monte Carlo limits |

Intervals describe only Monte Carlo error for the specified simulation. Each accepted cluster partition is recovered independently from the retained site membership; the full design is never truncated to the remaining sites. Cross-geometry differences incorporate the changed population, weights, covariance, allocations and pool rankings.
