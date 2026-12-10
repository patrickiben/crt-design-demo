# Randomization and bootstrap checks on the original 57 MAP locations

From the reviewer package root, run the commands below in the locked R environment with Python 3. The full run generates 4,000 trials in each of 30 scenarios. It saves a compressed file of trial-level results for each scenario and the five aggregate tables. The native run used one R process and took 39 seconds on the study machine. For a short benchmark use 64 and benchmark as the last two R arguments.

    scratch=$(mktemp -d)
    Rscript --vanilla reframe_runs/g4_calibration/calibrate.R . "$scratch/full" 4000 full
    python3 reframe_runs/g4_calibration/verify_outputs.py "$scratch/full"

## Assignment and tests

The original site and cluster programs supply the candidate builders and binomial outcome generators. The site pools contain 6,000, 1,500 and 40 oriented assignments. The whole-cluster analysis uses each distinct site assignment and the partition retained for it by the design engine. Every design assigns equal mass to each recorded orientation except SR-FULLmix. That design samples a partition according to its top-40 frequency, then samples uniformly within the selected partition. The program uses these probabilities and the arm orientations actually available at allocation.

The observed outcome vector contains the 57 empirical site logits. For each possible site allocation, fit ordinary least squares to these logits with arm, stratum and baseline logit. For each possible whole-cluster allocation, average the fixed site outcomes and baseline logits within that candidate's clusters and fit the corresponding cluster ANCOVA. Compare the observed absolute arm coefficient or absolute conventional t statistic with all values under the assignment law. The studentized test uses the absolute t statistic. Its exact p is the sum of assignment probabilities for candidates at least as extreme as observed, including ties. Comparisons use a numerical tolerance of 1e-12. The primary decision rule is p ≤ 0.05. The rejected_strict column gives p < 0.05. The two rules can give different answers in a pool of 40 orientations.

The randomization and randomization_t rows use the joint allocation and partition law. The condition_partition and condition_partition_t rows retain the observed partition and renormalize its eligible assignment probabilities. The site designs have one fixed set of allocation units. When the latent cluster effects arise after selecting a partition (the split-variance sensitivity), the unconditional mixed-partition calculation lacks assignment-invariant site outcomes. The results report conditional inference for that sensitivity. Each of the composite pool’s five partitions permits at most 13 recorded orientations, so a test conditioning on partition cannot reject at 0.05. The fixed spectral eight-cluster design has 36 orientations in 18 complementary pairs. Each pair gives identical absolute statistics, setting its lowest attainable p at 2/36.

At zero treatment and zero contamination, risks do not change across assignments with the latent site field held fixed. One common draw per site gives an assignment-invariant realization of the binomial outcomes. The randomization test holds that realized vector fixed. Contamination can change outcomes at a zero target effect. Rows with delta=0 and cc=0.35 give rejection probabilities in this separate scenario. Under delta=log(0.5) the rejection rate measures power against an assignment effect. The model comparator uses the t reference with 53 residual degrees of freedom at sites and K−4 at whole clusters. The historical model test used p < 0.05, which gives the same decisions for its continuous statistics in these trials.

## Bootstrap comparisons

For the 40-orientation site design and fixed eight-cluster spectral design with independent site deviations, the within-trial bootstrap applies Rademacher signs to leverage-adjusted residuals from the model without treatment and recomputes the usual full-model t statistic. The eight-cluster check enumerates all 256 sign patterns. The site check samples 999 independent patterns and includes the observed test in the Monte Carlo correction. The sign stream is separate from outcome generation. This approximate model-based reference rejected in 282 and 273 of 4,000 fixed eight-cluster sharp-null trials on two seeds. Spatial dependence across analysis units invalidates independent residual signs, so the spatial panels omit this bootstrap.

A separate 4,999-draw paired bootstrap quantifies simulation uncertainty in differences in rejection rates. It resamples whole trials, preserving the pairing of the test decisions. The implementation resamples the counts of trial-level differences −1, 0 and +1 with their multinomial law. The increment column counts trials rejected by the named method alone and decrement counts trials rejected by the model alone. The intervals condition on the specified candidate pool, inputs and generating assumptions.

## Files

- out/support.csv records assignment counts and weights, pooled complements and the randomization test on a fixed artificial outcome vector for all 12 designs. The minimum p and rejection mass on this vector depend on its ranks. The structural lower bounds stated above hold for every outcome vector.
- out/partition_support.csv records each selected partition’s frequency and conditional support.
- out/calibration.csv contains counts, rates, exact binomial confidence intervals for the simulation rejection probability, Monte Carlo errors and bias. A zero event count has a positive upper interval endpoint. The historical flag identifies the 12 original 4,000-trial seeds. Fresh repeats use independent seeds.
- out/paired_comparisons.csv gives differences and paired uncertainty.
- out/matched_historical.csv identifies the 12 historical scenarios. The program checks every published rounded ANCOVA row, the exact rejection count and the full-precision bias from the Monte Carlo supplement.

The analysis uses the original MAP geography and these fixed finite pools. The article’s intervals for the insulated conditional log odds ratio use model-based inference. The sharp-null randomization test cannot be inverted for that insulated effect under the contamination model without additional potential-outcome assumptions.
