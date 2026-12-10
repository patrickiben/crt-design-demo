# Study Guide: Contamination Control in Spatial Cluster Randomized Trials (HSORM Edition)

> **G14 RELEASE NOTICE (OPEN HUMAN ROWS): Locked to HSORM manuscript (CRT_HSORM_manuscript.tex SHA-256 1e95d041df3f; CRT_HSORM_manuscript_sn.pdf SHA-256 e2630c76850c; 2026-12-08). Machine checks green; human claim review, human plain-language/jargon review, human 12-item transfer assessment, and human semantic-equivalence reviews are PENDING.**

## 1. What We Are Doing and Why It Matters (Entries E01-E15)

In a cluster randomized trial, people and parasites move across community borders. When risk mixes between treated and control neighbors, the two arms look more alike and the measured effect shrinks toward zero. This study places four allocation strategies and three analysis strategies head-to-head on 57 archived Ugandan malaria survey coordinates (10,281 examinations when paired assays are counted once; median nearest-neighbor distance 5.89 km) against one shared conditional target: the mean within-site log odds ratio at zero cross-arm exposure (set to log 0.5 under the alternative and 0 under the null).

## 2. Headline Results at a Glance (Entries E38-E63)

- **Balance alone does not control contamination (E38, E65):** Covariate-constrained randomization matched prevalence and log examined count and raised power (0.893 vs 0.864), but left mean saturated exposure at 0.576 vs 0.570 and tilt-corrected bias at 0.272 to 0.284.
- **Whole clusters win the original comparison at c = 0.35 (E38-E43, E47):** Grouping nearby sites cut mean exposure to 0.185 to 0.222 and tilt-corrected bias to 0.094 to 0.129 (13.5% to 18.6% of the effect). With fair arm labels and paired assays counted once, the interpolated RMSE crossover ranged from 0.10 to 0.26 (0.102 to 0.162 independent, 0.148 to 0.207 at 10 km, 0.179 to 0.257 at 50 km). Without contamination (c = 0), site designs had higher power (0.998 to 1.000 vs 0.682 to 0.945) and lower RMSE (0.123 to 0.132 vs 0.149 to 0.222).
- **Resolution matters more than clustering algorithm (E44-E45, E66):** Individual partition bias separated cleanly by K (0.100 to 0.112 at K = 8, 0.117 to 0.128 at K = 12, 0.137 to 0.164 at K = 16), while finer partitions kept higher power (0.909 to 0.945 vs 0.739 to 0.835 at c = 0.35).
- **Post hoc site search shifted RMSE but broke ordinary inference under shared risk (E49-E53, E67):** Iterative within-stratum swaps shifted crossovers to 0.35 to 0.57 (0.31 to 0.98 across eight candidate sets; five above 0.8 unsupported up to 1.0) and slightly beat all nine cluster pools on RMSE at c = 0.35 in six of eight sets at 10 km and all eight at 50 km. Because swaps kept 11 pairs always together and 95.2% of pairs within 5 km co-assigned, true variance exceeded ordinary OLS variance by 1.54x (10 km) and 2.04x (50 km). Its ordinary 5% test rejected the sharp null in 9.5% (10 km) and 13.1% (50 km) of trials, and 95% coverage fell to 75.7% and 71.7% (69.5% to 81.1% across all 16 searched designs).
- **Kernel dependence and exposure adjustments (E52, E55-E56, E59-E61, E68):** Under 10-km exponential exposure decay, every cluster pool again beat the searched site design independently and at 10 km. Exposure-adjusted site regression lost coverage under wrong kernels (0.510 to 0.729 under exponential decay, 0.726 to 0.752 under inverse distance) and over-rejected under shared risk (0.091 to 0.162; latent-logit variance ratio 1.262 to 2.312).

## 3. Five Key Mechanisms Every Reader Should Master

1. **Latent-logit variance inflation (E56, E67, S03):** Least-exposed sites sit inside pockets of same-arm neighbors. When neighboring sites share unexplained risk, OLS treats correlated pockets as independent observations, underestimating true variance by 1.262x to 2.312x (exposure analyses) or 1.54x to 2.04x (searched sites).
2. **Arm-label tilt and the Fair-Complement Rule (E32, E40-E41, E69, S04):** The composite score's raw 0.085 bias beat uniform K = 8 (0.107) only because asymmetric metrics and fresh bootstraps tilted baseline risk by 0.132 toward the treated arm (-0.021 tilt). Under fair coin labels, its noise-free bias was 0.1105 vs 0.1046. Rule: select unordered complementary pairs and flip a fair coin within each pair.
3. **Non-sharp zero-target null and contrast reversal above c = 0.58 (E25, E31, E57, E74, S02):** Under Equation (3), cross-arm mixing shifts baseline risks even when delta = 0, so zero-target rejection (7.6% to 14.3% original sites; 2.9% to 5.7% clusters) is not sharp-null Type I error. Complementary contrasts equal delta*(1 - 2*c*s_i), which reverses sign once c*s_i > 0.5 (possible above c = 0.58).
4. **Two-stage residual shrinkage vs cluster ANCOVA (E29-E30, S15-S19):** Omitting the arm indicator in Stage 1 of the Hayes and Moulton two-stage method shrinks the estimated effect by a factor (1 - D) and its K - 2 test over-rejects; cluster ANCOVA eliminates both defects.
5. **Design-engine VFE defect and exact-test support ceiling (E19, E54, S07, S12):** The composite's top-weighted metric (VFE, weight 0.220) was a BIC scoring the partition rather than the allocation, forcing 37 of top 40 allocations into K = 8. Fixed spectral K = 8 has 36 complementary allocations, giving minimum two-sided exact p = 2/36 > 0.05 (0% exact power).

## 4. Global Nonclaims (NC1-NC6)

- **NC1.** The assignments and trial outcomes are simulated on archived survey coordinates; these simulations do not calibrate the gravity model against intervention-specific movement or outcomes on this geography.
- **NC2.** Reducing cross-arm exposure lowers contamination bias in this model, but it does not eliminate spillover or restore the stable unit treatment value assumption.
- **NC3.** Lower root-mean-square error from the post hoc site search does not mean valid ordinary inference: under shared risk, its ordinary 5% test rejected too often and its 95% intervals undercovered.
- **NC4.** Exact-test power under the alternative was not evaluated for the searched site designs, and the exact sharp-null test does not supply valid effect intervals under interference.
- **NC5.** The exposure-adjusted site analysis depends on the assumed decay kernel and lost coverage when the generating kernel differed.
- **NC6.** Complementary pairs with a fair coin remove arm-label baseline tilt, not contamination attenuation bias.

## 5. Locked 12-Item Transfer Assessment, Answer Key, and Teach-Back Rubric

Passing bar for human assessment: at least 10/12 overall, 4/4 BOUNDARY items, at least 3/4 TRANSFER items, and 4/4 on the one-sentence teach-back rubric.

**Q1 (CORE).** What is the primary target estimand of this study, and why does estimating it from a randomized trial with spatial spillover require extrapolation?

*Answer key:* The estimand is the mean within-site log odds ratio at zero cross-arm exposure, conditional on baseline and latent risk (comparing all-treated against all-control). Because every randomized allocation assigns both arms within each stratum and the gravity kernel is positive for all pairs, every site has nonzero cross-arm exposure, so zero exposure is never directly observed.

**Q2 (CORE).** Why did covariate-constrained randomization for baseline balance alone fail to reduce contamination bias relative to simple site randomization?

*Answer key:* Balance selection matched mean prevalence and log examination count between arms without penalizing intersite proximity or cross-arm exposure. Its mean saturated exposure stayed at 0.576 versus 0.570 under simple randomization, so tilt-corrected bias stayed nearly identical (0.272 to 0.284).

**Q3 (CORE).** Why did whole-cluster allocation reduce contamination bias and beat the original site designs on RMSE at c = 0.35, and what did clustering cost when c = 0?

*Answer key:* Grouping nearby sites into whole clusters kept neighbors in the same arm, cutting mean saturated exposure from 0.570 to 0.185-0.222 and tilt-corrected bias to 0.094-0.129. Without contamination (c = 0), clustering reduced effective degrees of freedom and increased variance, lowering power (0.682-0.945 vs 0.998-1.000 for sites) and raising RMSE.

**Q4 (CORE).** How did the post hoc site search improve RMSE at c = 0.35 under the inverse-square model, and why did its ordinary 5% site test reject too often under shared risk?

*Answer key:* Iterative within-stratum swaps lowered mean cross-arm mixing weight c*s_i from 0.200 to 0.101 at c = 0.35 by keeping nearby pairs in the same arm (11 pairs always co-assigned; 95.2% co-assignment within 5 km). Because those induced spatial groups also shared latent risk at 10 and 50 km, true variance exceeded the ordinary least-squares variance estimate by 1.54x and 2.04x, pushing sharp-null rejection to 9.5% and 13.1% and 95% coverage down to 75.7% and 71.7%.

**Q5 (BOUNDARY).** A colleague reads the abstract and says, 'The Uganda malaria simulation proves that searched site designs are better than cluster randomization for real malaria field trials.' Name two manuscript boundaries that refute this claim.

*Answer key:* (1) All assignments and outcomes are simulated on archived coordinates under an assumed gravity kernel, without calibrating movement or field outcomes (NC1); (2) Under shared risk, searched site designs suffered ordinary test over-rejection and interval undercoverage (70%-77%), exact-test power under the alternative was not evaluated, and switching to exponential exposure decay at 10 km restored lower RMSE for every cluster pool under independent and 10-km shared risk (NC3, NC4).

**Q6 (BOUNDARY).** Does constructing an allocation pool of complementary arm-swapped pairs and flipping a fair coin eliminate contamination bias? Explain precisely what it does and does not remove.

*Answer key:* No. Complementary pairs with a fair coin remove arm-label baseline tilt (bias at delta = 0 from systematic baseline differences between treated and control labels), not contamination attenuation bias under a nonzero treatment effect (NC6).

**Q7 (BOUNDARY).** Why can elevated rejection rates at delta = 0 and c = 0.35 (0.076 to 0.143 for unadjusted site tests) not be interpreted simply as standard Type I error under an assignment-invariant sharp null?

*Answer key:* Under Equation (3), when c > 0 the blend mixes opposite-arm neighbors' baseline logits and latent deviations into each site's risk. Changing the allocation changes site risks even when delta = 0, making the zero-target null non-sharp; departures from 5% reflect both assignment-dependent background mixing and any spatial working-variance mismatch.

**Q8 (BOUNDARY).** Why are crossings near c = 0.8 to 1.0 on the searched-design stress-test grid not ordinary linear extensions of moderate contamination (c = 0.35), and what happened to the 54-coordinate and microscopy-baseline sensitivity checks with respect to the searched design?

*Answer key:* Because the complementary within-site contrast is delta*(1 - 2*c*s_i), once c*s_i > 1/2 (possible above c approx 0.58) the model reverses rather than merely attenuates contrasts at the most exposed sites, and five candidate-set crossings above 0.8 were statistically unsupported up to c = 1. Separately, the survey-input and 54-coordinate sensitivity checks tested only the original site and cluster pools, not the post hoc searched site design.

**Q9 (TRANSFER).** Suppose you plan a spatial trial with 8 fixed clusters (4 per stratum, 36 balanced allocations forming 18 complementary pairs) and intend to rely on a nonrandomized two-sided exact randomization test at alpha = 0.05. What happens to your power, and why?

*Answer key:* Power is 0%. Because complementary orientations yield symmetric two-sided test statistics across 36 equally likely allocations, the smallest attainable two-sided exact p-value is 2/36 > 0.05, so the test can never reject at the 5% level regardless of effect size.

**Q10 (TRANSFER).** A trial analyst proposes keeping simple site randomization and adding three spillover regression terms assuming an inverse-square distance kernel so they can avoid clustering. What two failure modes from this paper should make them cautious?

*Answer key:* (1) Kernel misspecification: even with zero between-site variance, coverage collapsed to 0.510-0.729 under exponential decay and 0.726-0.752 under d^-1 when the fitted model assumed d^-2 (NC5); (2) Spatial dependence: under 10- and 50-km shared risk without contamination, ordinary exposure-adjusted tests over-rejected (0.091 to 0.162) because the least exposed sites lie in spatially correlated groups.

**Q11 (TRANSFER).** An automated design optimizer maximizes a 10-metric composite score whose highest-weight term is the BIC of a cluster-factor regression on baseline residuals, and also uses fresh unshared bootstrap resamples for four metrics. What two concrete design distortions does this paper's audit warn you to expect?

*Answer key:* (1) Because the BIC metric depends only on the cluster partition and not on which clusters are treated, it forces selection toward coarse partitions (37 of top 40 at K = 8) rather than ranking allocations; (2) Asymmetric metrics and unshared bootstrap noise break arm-label symmetry, letting only half the top 40 have complements and inducing arm-label tilt (-0.022 to -0.021) that looks like bias reduction unless checked.

**Q12 (TRANSFER).** In a new geography with irregular site spacing, you run a local-search site algorithm that co-assigns nearby pairs to cut cross-arm exposure. Before choosing it over whole-cluster ANCOVA, what three operating checks does the Discussion tell you to run?

*Answer key:* (1) Check ordinary sharp-null rejection and interval coverage under plausible spatial correlation ranges, because induced co-assignment inflates true variance over ordinary SEs; (2) Test sensitivity across candidate seeds and plausible alternative decay kernels (e.g., exponential vs power-law); (3) Check both zero-target rejection under cross-arm background mixing and the power and interval validity of the planned inference procedure (exact vs model-based).

### One-Sentence Teach-Back Rubric (4/4 Required)

- **R1_ESTIMAND:** Names the target estimand (mean within-site log odds ratio at zero cross-arm exposure) or the bias-precision trade-off under spatial contamination.
- **R2_REVERSAL:** States that original site strategies beat clusters without contamination, whole clusters had lower bias and RMSE at moderate contamination (c=0.35), and a post hoc site search shifted that crossover higher.
- **R3_INFERENCE:** Includes the inference warning that searched site designs over-rejected under the sharp null and undercovered 95% intervals under shared risk.
- **R4_SCOPE:** Preserves the simulation/geography scope (archived Ugandan coordinates under an assumed exposure kernel, not calibrated to field movement or outcomes).

## 6. Complete Reading Map (90 Main Companion Entries + 28 Online Resource Entries)

- **E01.** Abstract overview: spillover, the zero-exposure target, and the basic design comparison *(Lines 36-38; MODELED_LOCKED)*
- **E02.** Abstract headline: when whole clusters beat the original site designs on RMSE *(Lines 38-38; MODELED_LOCKED)*
- **E03.** Abstract warning: why the post hoc site search beat RMSE yet failed planned inference *(Lines 38-38; MODELED_LOCKED)*
- **E04.** Keywords and how to orient yourself in this simulation study *(Lines 40-41; SCOPE)*
- **E05.** Introduction: how cross-border spillover causes contamination and bias toward no effect *(Lines 44-45; DEFINITION)*
- **E06.** Design-side remedies in prior work: covariate balance, buffers, and spatial separation *(Lines 47-47; INTERPRETIVE)*
- **E07.** Theoretical interference lineages: Leung's rate-optimal designs and the bias-variance trade-off *(Lines 47-47; INTERPRETIVE)*
- **E08.** Analysis-side spillover models, Watson's anchoring limit, and Walther's regular-grid study *(Lines 47-47; INTERPRETIVE)*
- **E09.** One shared estimand and the four-step design ladder on 57 Ugandan coordinates *(Lines 49-49; DEFINITION)*
- **E10.** Comparing site-level and cluster-level analyses under independent and shared site risk *(Lines 49-49; SCOPE)*
- **E11.** The four guiding questions of the study *(Lines 51-51; SCOPE)*
- **E12.** Methods aims and ADEMP simulation reporting structure *(Lines 54-57; SCOPE)*
- **E13.** Setting and data: filtering Uganda MAP surveys from 110 points down to 57 sites *(Lines 59-60; MEASURED_DATED)*
- **E14.** Paired microscopy and rapid tests: why assay deduplication changes counts from 2,800 to 10,281 *(Lines 62-62; MEASURED_DATED)*
- **E15.** Coordinate discrepancies (113 and 258 km), aggregate limits, and great-circle site spacing *(Lines 62-64; MEASURED_DATED)*
- **E16.** Stratified equal-split rule and averaging over an allocation pool *(Lines 66-67; DEFINITION)*
- **E17.** Site allocation: the 6,000-plan pool and the three original site strategies *(Lines 69-74; DEFINITION)*
- **E18.** Whole-cluster partitioning: five clustering algorithms, singleton rejection, and eight admissible maps *(Lines 76-76; DEFINITION)*
- **E19.** Deduplicating cluster allocations to 331 plans and the three primary cluster pools *(Lines 78-83; DEFINITION)*
- **E20.** The six additional cluster pools and the eight individual partition panels *(Lines 84-84; DEFINITION)*
- **E21.** The gravity exposure mapping and saturated cross-arm exposure s_i *(Lines 86-87; ANALYTIC)*
- **E22.** Equation 1: defining the boundary-insulated within-site log odds ratio target *(Lines 89-93; ANALYTIC)*
- **E23.** Why zero exposure means extrapolating to all-treated versus all-control *(Lines 95-95; ANALYTIC)*
- **E24.** Equations 2 and 3: pre-contamination log odds and the cross-arm contamination blend *(Lines 97-105; ANALYTIC)*
- **E25.** Outcome counts, mixing weights, and why contrast reversal happens above c about 0.58 *(Lines 106-106; ANALYTIC)*
- **E26.** Between-site variance (ICC = 0.05), spatial Gaussian fields (10 and 50 km), and simulation grid *(Lines 108-113; DEFINITION)*
- **E27.** Analyzing at the unit of randomization and what 'unadjusted' means *(Lines 115-116; DEFINITION)*
- **E28.** Site-level empirical logit regression: unadjusted, 70% exclusion, and exposure-adjusted *(Lines 118-124; DEFINITION)*
- **E29.** Whole-cluster analysis of covariance (ANCOVA) and exclusion fit safeguards *(Lines 126-126; DEFINITION)*
- **E30.** Why the deposited two-stage cluster analysis attenuated effects and over-rejected *(Lines 128-128; MODELED_LOCKED)*
- **E31.** Performance measures, sharp null versus contaminated zero-target null, and MCSEs *(Lines 130-131; DEFINITION)*
- **E32.** Arm-label baseline tilt and how noise-free tilt subtraction works *(Lines 133-133; ANALYTIC)*
- **E33.** Direct crossover simulations across 17 contamination strengths with fair arm labels *(Lines 135-135; DEFINITION)*
- **E34.** Survey-input sensitivities, the 54-coordinate rebuild, and eight rebuilt design catalogs *(Lines 137-138; DEFINITION)*
- **E35.** The post hoc local-exchange site search, four kernels, 100,000-trial calibration, and exact tests *(Lines 140-140; DEFINITION)*
- **E36.** Alternative kernels, 22 gravity-mass versions, and the Yemen and Louisiana testbeds *(Lines 142-142; DEFINITION)*
- **E37.** Software environment, reproducibility archives, and transparent AI plus human verification disclosure *(Lines 144-147; SCOPE)*
- **E38.** Results overview: contamination bias and RMSE across the original site and cluster ladder *(Lines 150-155; MODELED_LOCKED)*
- **E39.** Table 1 walkthrough: reading all six designs under independent site risks *(Lines 157-177; MODELED_LOCKED)*
- **E40.** Unmasking the composite score's apparent win: why arm-label tilt created 0.085 versus 0.107 *(Lines 179-179; MODELED_LOCKED)*
- **E41.** The odd-stratum site tilt (15 of 29 north) and tilt-corrected biases across all nine cluster pools *(Lines 181-181; MODELED_LOCKED)*
- **E42.** Spillover bias versus power cost when neighboring sites share risk (10 and 50 km) *(Lines 183-183; MODELED_LOCKED)*
- **E43.** Table 2 walkthrough: comparing all six designs under 10-km and 50-km shared site risks *(Lines 185-213; MODELED_LOCKED)*
- **E44.** Cluster resolution dominates clustering algorithm: non-overlapping bias tiers across K=8, 12, and 16 *(Lines 215-216; MODELED_LOCKED)*
- **E45.** Table 3 walkthrough: reading all eight individual cluster partitions side by side *(Lines 218-240; MODELED_LOCKED)*
- **E46.** Without contamination, site allocation wins decisively on both power and RMSE *(Lines 242-243; MODELED_LOCKED)*
- **E47.** Direct fair-label RMSE crossovers: 0.102 to 0.257 across original pools and variance structures *(Lines 245-245; MODELED_LOCKED)*
- **E48.** Crossover stability under assay fixes, 54-coordinate rebuild, and eight rebuilt design catalogs *(Lines 245-245; MODELED_LOCKED)*
- **E49.** How the post hoc site search shifted crossovers to 0.354-0.568 on the original candidate set *(Lines 247-247; MODELED_LOCKED)*
- **E50.** Design-search sensitivity across eight candidate sets: crossings 0.31 to 0.98 and MCSE ties *(Lines 247-247; MODELED_LOCKED)*
- **E51.** Eight rebuilt design catalogs: when searched sites fail or never reverse against clusters *(Lines 249-249; MODELED_LOCKED)*
- **E52.** Testing four generating kernels on the searched site design: why 10-km exponential decay flips back to clusters *(Lines 251-251; MODELED_LOCKED)*
- **E53.** Why the searched site design breaks ordinary tests (9.5%-13.1%) and 95% intervals (70%-77%) *(Lines 253-253; MODELED_LOCKED)*
- **E54.** Exact randomization tests on cluster pools: support ceilings (2/36) and power drops (82.6% to 57.4%) *(Lines 255-255; MODELED_LOCKED)*
- **E55.** Sharp-null Type I error inflation in exposure-dependent site analyses under shared risk *(Lines 257-258; MODELED_LOCKED)*
- **E56.** The latent-logit variance ratio (1.262 to 2.312): the exact mathematical cause of Type I inflation *(Lines 260-260; ANALYTIC)*
- **E57.** Rejection at a zero target effect under contamination across original and rebuilt catalogs *(Lines 262-262; MODELED_LOCKED)*
- **E58.** Table 4 walkthrough: sharp-null Type I error across all five design-analysis rows *(Lines 264-281; MODELED_LOCKED)*
- **E59.** Excluding the 30% most exposed sites: why it helps site RMSE but hurts cluster RMSE and fit rate *(Lines 283-284; MODELED_LOCKED)*
- **E60.** Exposure-adjusted site regression and the oracle GLS spatial-covariance benchmark *(Lines 286-286; MODELED_LOCKED)*
- **E61.** Kernel misspecification: why exposure-adjusted coverage collapses to 0.510 when the kernel is wrong *(Lines 288-289; MODELED_LOCKED)*
- **E62.** Twenty-two gravity-mass versions: proving spatial geometry, not site weights, drives the ladder *(Lines 291-291; MODELED_LOCKED)*
- **E63.** Corroboration on Yemen cholera governorates and Louisiana COVID-19 parishes *(Lines 293-293; MODELED_LOCKED)*
- **E64.** Discussion synthesis: why allocation unit and cluster count drove the main original gains *(Lines 295-297; INTERPRETIVE)*
- **E65.** Why covariate-constrained randomization improves precision without controlling contamination *(Lines 299-299; INTERPRETIVE)*
- **E66.** Whole clusters, Leung's bias-variance trade-off, and rebuilt-catalog bias tiers *(Lines 301-301; INTERPRETIVE)*
- **E67.** Why the post hoc site search secretly recreated clusters and doubled true variance *(Lines 301-301; MODELED_LOCKED)*
- **E68.** Concentration of gravity weight (97.6% in five pairs) and why exposure adjustments are fragile *(Lines 303-303; MODELED_LOCKED)*
- **E69.** The Fair-Complement Rule: how to guarantee unbiased arm labeling by design *(Lines 305-305; INTERPRETIVE)*
- **E70.** Comparing this study with Walther et al. (2026): fixed regular grids versus irregular partitions *(Lines 307-307; INTERPRETIVE)*
- **E71.** Limitation 1: one archived geography and the 62.6% paired-assay weight sensitivity *(Lines 309-309; SCOPE)*
- **E72.** Limitations 2 and 3: assumed contamination strength, scale invariance, and mosquito flight distances *(Lines 309-309; SCOPE)*
- **E73.** Limitations 4 and 5: assumed ICC/spatial ranges, oracle GLS, and the whole-cluster exposure gap *(Lines 311-311; SCOPE)*
- **E74.** Limitation 6: the non-sharp zero-target null and contrast reversal above c about 0.58 *(Lines 311-311; ANALYTIC)*
- **E75.** Limitations 7 and 8: equal cluster weighting, search asymmetry, and missing household/bed-net covariates *(Lines 311-311; SCOPE)*
- **E76.** A practical simulation workflow for trial designers facing spatial contamination *(Lines 313-313; INTERPRETIVE)*
- **E77.** Conclusions part 1: the original ladder, weighting trade-offs, and the searched-site inference caveat *(Lines 315-316; MODELED_LOCKED)*
- **E78.** Conclusions part 2: kernel dependence, zero-target rejection sensitivity, and fair arm labeling *(Lines 316-316; MODELED_LOCKED)*
- **E79.** Abbreviations reference guide for readers *(Lines 318-319; DEFINITION)*
- **E80.** Statements and Declarations: ethics exemption and consent for public aggregate data *(Lines 321-327; SCOPE)*
- **E81.** Data and code availability: public sources, OSF v1.2.0, Zenodo preprint, and Online Resources 5-6 *(Lines 329-330; MEASURED_DATED)*
- **E82.** Competing interests, unfunded independent status, and sole-author responsibility *(Lines 332-339; SCOPE)*
- **E83.** Acknowledgements and provenance boundary from the 2019 University of Colorado Anschutz project *(Lines 341-342; SCOPE)*
- **E84.** Online Resource 1 roadmap (ESM_1.pdf): survey audit, algebra, variance ratios, and calibration *(Lines 347-348; SCOPE)*
- **E85.** Online Resource 2 roadmap (ESM_2.pdf): the ten-metric design engine, weights, and defects *(Lines 350-350; SCOPE)*
- **E86.** Online Resource 3 roadmap (ESM_3.pdf): two-stage cluster analysis versus cluster ANCOVA *(Lines 352-352; SCOPE)*
- **E87.** Online Resource 4 roadmap (ESM_4.pdf): sigma=0 binomial runs, kernels, masses, and Yemen/Louisiana *(Lines 354-354; SCOPE)*
- **E88.** Online Resource 5 roadmap (ESM_5.zip): core reproducibility package and reproduction guide *(Lines 356-356; SCOPE)*
- **E89.** Online Resource 6 roadmap (ESM_6.zip): extended robustness scripts, catalogs, and calibration *(Lines 358-358; SCOPE)*
- **E90.** Putting the entire paper together: a decision map for planning your own spatial CRT *(Lines 358-358; INTERPRETIVE)*

### Online Resources Technical Companion (S01-S28)

- **S01.** From 1,474 archive records to 57 sites, paired assays, and coordinate offsets *(Online Resource 1 (ESM_1.pdf), Section 1: Survey data; MEASURED_DATED)*
- **S02.** Exact algebra of saturated exposure and Equation 1.1 *(Online Resource 1 (ESM_1.pdf), Sections 2 and 3: Exposure mapping and the contamination blend; ANALYTIC)*
- **S03.** Why spatially shared risk inflates site-level Type I error *(Online Resource 1 (ESM_1.pdf), Section 4: Variance of the site-level estimates under shared variance; ANALYTIC)*
- **S04.** The arm-label tilt theorem and noise-free bias subtraction *(Online Resource 1 (ESM_1.pdf), Section 5: The arm-label tilt and its removal; ANALYTIC)*
- **S05.** Direct fair-label crossover simulations and sensitivity stress tests *(Online Resource 1 (ESM_1.pdf), Section 6: The RMSE crossover; MODELED_LOCKED)*
- **S06.** Exact Monte Carlo uncertainty formulas for bias, RMSE, and rates *(Online Resource 1 (ESM_1.pdf), Section 7: Monte Carlo standard errors; DEFINITION)*
- **S07.** Zero-target false alarms, missing fits, and the 2/36 exact-test floor *(Online Resource 1 (ESM_1.pdf), Section 8 (subsections 1 and 2): Zero-target rejection and finite assignment support; MODELED_LOCKED)*
- **S08.** Oracle GLS repair, searched-site miscalibration, and script provenance *(Online Resource 1 (ESM_1.pdf), Section 8 (subsection 3) and Section 9: Calibration, oracle GLS, and provenance; MODELED_LOCKED)*
- **S09.** How 15 clustering setups yielded 8 partitions and 331 unique plans *(Online Resource 2 (ESM_2.pdf), Section 1: The candidate allocations; MODELED_LOCKED)*
- **S10.** Exact code definitions of the seven balance and topology metrics *(Online Resource 2 (ESM_2.pdf), Section 2 (Pillars 1 and 2): Balance and topology metrics; DEFINITION)*
- **S11.** Exposure profiles, 1,000-draw standardization, and the dropped weight factor *(Online Resource 2 (ESM_2.pdf), Section 2 (Pillar 3) and Section 3: Exposure metrics and CRITIC-entropy weighting; DEFINITION)*
- **S12.** Forensic audit of the ten-metric engine's structural defects *(Online Resource 2 (ESM_2.pdf), Section 4: Defects found; MODELED_LOCKED)*
- **S13.** Correlation structure, leave-one-out ablation, and VFE dominance *(Online Resource 2 (ESM_2.pdf), Section 5: The influence of each metric on the ranking; MODELED_LOCKED)*
- **S14.** Inside the top-scoring Spectral K=8 draw, directed flux, and code map *(Online Resource 2 (ESM_2.pdf), Sections 6, 7, and 8: The highest-scoring allocation, directed flux, and provenance; MODELED_LOCKED)*
- **S15.** Two-stage residual testing versus cluster ANCOVA *(Online Resource 3 (ESM_3.pdf), Section 1: The two analyses; DEFINITION)*
- **S16.** Side-by-side comparison under independent site risk *(Online Resource 3 (ESM_3.pdf), Section 2: The two analyses side by side; MODELED_LOCKED)*
- **S17.** Shared spatial risk at 10 and 50 km and the eight partitions *(Online Resource 3 (ESM_3.pdf), Section 2: The two analyses side by side; MODELED_LOCKED)*
- **S18.** Why omitting the arm shrinks the two-stage estimate *(Online Resource 3 (ESM_3.pdf), Section 3: The two faults of the two-stage analysis; ANALYTIC)*
- **S19.** How K-2 degrees of freedom inflate Type I error and where the numbers come from *(Online Resource 3 (ESM_3.pdf), Section 3-4: Degrees of freedom and provenance; MODELED_LOCKED)*
- **S20.** The zero-variance binomial baseline and nonlinear tilt removal *(Online Resource 4 (ESM_4.pdf), Section 1: The analysis without between-site variance, and the tilt; MODELED_LOCKED)*
- **S21.** Site designs without between-site variance across contamination strengths *(Online Resource 4 (ESM_4.pdf), Section 2: Site designs on the survey geography; MODELED_LOCKED)*
- **S22.** Whole-cluster pools under site-count binomial regression *(Online Resource 4 (ESM_4.pdf), Section 3: Whole clusters without between-cluster variance; MODELED_LOCKED)*
- **S23.** Why exposure-adjusted binomial and mixed models undercover under cluster variance *(Online Resource 4 (ESM_4.pdf), Section 4: The analysis adjusted for exposure on whole clusters with between-cluster variance; MODELED_LOCKED)*
- **S24.** When contamination follows a kernel the analysis did not assume *(Online Resource 4 (ESM_4.pdf), Section 5: Kernels that the designs did not assume; MODELED_LOCKED)*
- **S25.** Sensitivity to exclusion cutoff, elite pool size, and candidate-set seed *(Online Resource 4 (ESM_4.pdf), Section 6: Fraction excluded, pool size, and candidate set; MODELED_LOCKED)*
- **S26.** Yemen cholera governorates: an external corroboration on 20 units *(Online Resource 4 (ESM_4.pdf), Section 7: Yemen and Louisiana; MODELED_LOCKED)*
- **S27.** Louisiana COVID-19 parishes: directed flux, rare events, and a flat gain *(Online Resource 4 (ESM_4.pdf), Section 7: Yemen and Louisiana; MODELED_LOCKED)*
- **S28.** Twenty-two gravity-mass checks prove map layout drives the design ladder *(Online Resource 4 (ESM_4.pdf), Section 8-9: The gravity mass and provenance; MODELED_LOCKED)*
