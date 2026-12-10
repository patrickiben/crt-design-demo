# Stability of the 57-site results across independent design catalogues

The archived geography, denominator and exposure kernel are those of the original 57-site simulations. Index 0 uses the published catalogues and new independent outcome draws. Indices 1–8 each regenerate both the site and whole-cluster design procedures from the archived inputs. Counts from the two assays are combined in the deposited binomial sizes for the as-drawn analyses. The fair-label crossover also evaluates one count per paired-assay sample, retaining the same gravity mass. Geography and input sensitivity analyses are reported separately.

Run the following commands in this directory with the package R dependencies installed. The last command uses Python with pandas and NumPy.

```sh
for i in 1 2 3 4 5 6 7 8; do Rscript --vanilla build_candidate.R "$i"; done
for i in 0 1 2 3 4 5 6 7 8; do
    Rscript --vanilla direct.R "$i" 10000
    Rscript --vanilla fitted.R "$i" 10000
    Rscript --vanilla paired_bias.R "$i" 10000
done
Rscript --vanilla fitted.R 6 100000 confirm
Rscript --vanilla fitted.R 8 100000 confirm
Rscript --vanilla catalogue_inventory.R
python3 summarise.py
```

The design producer executes the original 250-row-resample weight computations, cluster starts and jittered retries, 1,000-split null standardization, balanced split sampling, six cluster resamples per stochastic metric and final score weighting. The latitude strata, candidate K values and scoring rules are fixed. The three site pools derive from 6,000 restratified site allocations per draw. The nine cluster pools are reconstructed from that draw’s ranked and deduplicated candidates. SR-FULLmix keeps its draw-specific FULL partition frequencies. Index, seed, partition sizes, top-40 composition, realized weights and null means/SDs are in `summary/`. A catalogue RDS holds the full scored candidate identities, memberships and scoring inputs for each redraw. The observed prevalences, elevation and geographic coordinates are fixed data, not random presimulation objects. The 250-resample stability component has a mathematical degeneracy in the deposited code: mean rank of all resampled rows is always (number of rows + 1)/2, so its variance is zero for each metric and the component supplies uniform weights. The six-resample spatial metrics and null draws can still change composite scores. Different upstream design objects were redrawn jointly; these runs do not apportion variability among those stages.

`results/seed_*_exact.csv` enumerates finite pool exposure, signed label tilt and ordinary fair-label bias on the noise-free logits. `*_direct.csv` evaluates fair arm orientation by paired trials at all 17 strengths, under three background variance structures and both denominator regimes. `*_contrasts.csv` gives site-minus-cluster paired MSE differences. `*_within_contrasts.csv` independently estimates paired moderate-strength bias differences within allocation unit and across resolutions. Each of these direct simulations uses 10,000 independent orientation pairs per variance structure and catalogue. A pair shares the latent site-risk draw, averages both orientations and draws fresh binomial outcomes per orientation/design/strength. `*_fitted.csv` instead uses 10,000 independent trials per scenario under the deposited orientations and sizes, fits site least squares or cluster ANCOVA and retains the original successful-fit denominators. Those files include all 12 design pools, each feasible individual whole-cluster partition, all three variance structures, both true effects, both endpoint strengths, ordinary and exposure-excluded estimates and exposure-adjusted site estimates. Every fit file reports counts and MCSEs. The two 100,000-trial confirmation runs use separate outcome seeds. The independent native R cross-check in `qualify_fitted.R` recomputes integer events, estimates and squared-error moments from scratch and checks them against the finite-sample C++ engine.

Per-cell spread files in `summary/` show every recorded measure's range across eight rebuilds alongside its within-draw MCSE and independently replayed historical result. Between-draw SD includes both catalogue and outcome variation. The optional variance-component estimate subtracts the mean squared within-draw MCSE and truncates at zero. Crossing MCSEs are conservative first-order upper estimates conditional on the two bracketing grid points, and simultaneous grid intervals use paired endpoint SEs with a Bonferroni correction over all 22,032 fresh grid tests. A changed interpolated crossing alone is not evidence for a changed design ordering. The number of fresh draws is eight, so extrema describe these realizations.

The eight-catalogue historical site-only binomial sensitivity is reported in Additional file 4, Table 4.7. Its analysis has no between-site variance. It answers a different question from the new site least-squares and cluster ANCOVA runs at latent ICC .05.
