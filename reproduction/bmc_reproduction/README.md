# Comparing design and analysis strategies for contamination control in spatial cluster randomized trials

For the journal submission, extract Additional_file_5.zip and Additional_file_6.zip into the same directory. Both archives contribute to one CRT_BMC_v2 folder. In a shell, run `unzip Additional_file_5.zip` and `unzip Additional_file_6.zip` from the same working directory, then enter `CRT_BMC_v2`. After extracting both archives, run `shasum -a 256 -c MANIFEST_sha256.txt` from `CRT_BMC_v2` to verify every delivered file except the root manifest itself. The narrower `reframe_runs/MANIFEST_sha256.txt` lists the delivered analysis files with paths relative to that directory.

The journal manuscript is `manuscript_BMC/CRT_BMC_manuscript_sn.pdf`. Its four additional files are in `manuscript_BMC/additional_files/`. The [result index](../reframe_runs/README.md) maps individual manuscript results to the scripts and outputs that produced them. The data are public survey and surveillance records. Treatment assignments and outcomes are simulated.

The scenario-level Monte Carlo standard errors for bias, RMSE, coverage and rejection are supplied in `reframe_runs/mc_uncertainty/out/`. Its README gives the fitting methods, denominators and commands for replay. The paired direct crossover has its own independent-batch uncertainty files.

## Reproduction

From the top of the extracted supplement, use Python 3.9 or newer and R 4.6.0. The tested macOS R package versions and repository records are in `bmc_reproduction/renv.lock`. With renv installed, run `Rscript -e 'renv::restore(lockfile="bmc_reproduction/renv.lock", prompt=FALSE)'` in a dedicated R project. To use an isolated restored library from Rscript with `--vanilla`, set `R_LIBS_USER` to its path before running the commands. The spatial R dependencies require their usual system libraries, including GDAL, GEOS, PROJ, udunits2 and a C++ compiler. The crossover also requires compilation with Rcpp. Use macOS or Linux for parallel runs. Worker count one runs the simulations serially.

```
python3 bmc_reproduction/replay.py tables --workers 2
python3 bmc_reproduction/replay.py calibration --byte-identical
python3 bmc_reproduction/replay.py crossover --workers 2
python3 bmc_reproduction/replay.py design
python3 bmc_reproduction/replay.py figures
python3 bmc_reproduction/replay.py published-primary --workers 4
python3 bmc_reproduction/replay.py primary --workers 4
python3 bmc_reproduction/replay.py build
```

Each command makes a temporary copy, removes the outputs being tested, executes the corresponding producer and compares the results to the supplied reference files. It authenticates the frozen scientific reference files against their SHA-256 digests before processing. For CSV files, portable replay preserves the exact header, row order, labels, counts, seeds, grid points, and decisions. Coverage, rejection and other count-derived event fractions retain their exact numeric values. Only the named continuous fields in `compare_csv.py` allow absolute error up to 1e-9 or relative error up to 1e-10. Add `--byte-identical` on the original platform to require matching CSV bytes. Table fragments and other non-CSV reference outputs use exact comparison. A failed comparison exits with an error. `tables` rebuilds the manuscript table-number report, four supplements' table rows, zero-effect rejection tables and conditional-estimand results from the frozen inputs and Monte Carlo results. It also runs the optimized site-pool inference calculation from the archived geometry and allocations. The dedicated `calibration` command reruns just that calculation and compares the three CSVs and the AF1 table fragment, including the simulated event counts, latent variance ratios and exact sharp-null test. `crossover` regenerates direct paired simulations, sufficient batch statistics, intervals and crossing brackets. `design` refits all eight physical partitions from the frozen survey. Eigensolvers and clustering libraries may assign different numeric IDs to the same memberships. `rebuild_design.R` aligns those arbitrary IDs to `cluster_labels.csv`, recorded before scoring or ranking, and fails if the physical memberships change. The labels determine the order of the seeded split and bootstrap draws. To reproduce the original pre-score capture on the native platform, create an empty directory and run `Rscript --vanilla bmc_reproduction/record_native_labels.R . PATH_TO_EMPTY_DIRECTORY`; compare its `cluster_labels.csv` with the one shipped here. This capture stops before null standardization and design scoring. The replay checks all 344 candidate identities and their metric matrices, all 331 unique allocations, the winning allocation, and the identities of the 40 retained allocations. `figures` adds native byte comparisons of the two caches and the four supplementary figures. R graphics, fonts and image encoders can vary by system; `design` checks the numerical data on Linux independently of rendering. `primary` regenerates all main cluster ANCOVA simulations and the site analyses under independent and shared variance. It takes substantially longer than table generation. `build` regenerates the submission PDF and four supplementary PDFs using TeX Live, zsh, BibTeX, LuaLaTeX, pdfLaTeX and Poppler, and compares extracted text and every rendered page. On the tested TeX Live 2025 toolchain, the five complete PDFs reproduce byte-for-byte. The generators omit optional wall-clock dates and trailer IDs; audited bookmarks, links, named destinations and page contents are preserved. Use `python3 bmc_reproduction/replay.py build --byte-identical` to require all five complete file hashes. Different font, TeX, renderer and R library versions can affect PDF or figure bytes. The fast table replay uses the included historical Monte Carlo outputs for additional-file robustness scenarios. Reproduction of each of these simulations from source is a separate operation; the relevant legacy scripts and output CSVs are in `supporting/`.

### Replaying a single primary scenario file

`published-primary` verifies the estimates used in the article and its supplements from the original seeds and full-size scenarios. For cluster allocations it runs the original generator and retains all reported two-stage and ANCOVA results (bias, RMSE, coverage, rejection and usable-fit count). For site allocation it runs the complete original producer and checks the site empirical-logit least-squares results. The scenario keys, counts and threshold frequencies must match exactly. Only bias and RMSE have the small cross-platform numerical tolerances stated above. For the revised Step 4 cluster producer this mode authenticates the original script and the precise auxiliary `glmer` assignment; it skips that one fit, which the BMC analysis does not use. `qualify_step4.R` compares the full per-replicate draw and outcomes, the retained fits and RNG states in both execution paths. The separate exposure-adjusted GLMM in Additional file 4, Table 4.4 has its own original producer and reviewer replay below.

`primary` runs all original fitters, including archived auxiliary models, and checks all original result columns. On Linux the auxiliary GLMM can cross a discrete CI or convergence boundary relative to the original macOS environment. Its observed discrepancy is a separate full-file finding; `published-primary` never rounds away a count or decision discrepancy. Both modes support the same selectors.

`primary` runs eight complete scenario files in order. Add `--primary-set NAME` to select exactly one file. Each selection uses the same simulations, seeds, replicate counts and comparison as the complete run. Keep the `MATCH` line for each completed set. For example, `python3 bmc_reproduction/replay.py primary --primary-set site-50km --workers 4` runs only the original 50 km site analysis.

| Name | Analysis |
|---|---|
| `cluster-ladder` | Independent site variance, nine cluster pools |
| `cluster-c0` | Cluster comparisons without contamination |
| `cluster-panel` | Eight individual partitions |
| `cluster-10km` | Cluster allocation with 10 km shared variance |
| `cluster-50km` | Cluster allocation with 50 km shared variance |
| `site-10km` | Site allocation with 10 km shared variance |
| `site-50km` | Site allocation with 50 km shared variance |
| `site-independent` | Deposited independent-site simulation grid |

## Linux arm64 environment

The verified container uses Linux arm64 and a digest-pinned Rocker base. From the root of the extracted supplement, build and run:

```
podman build --platform linux/arm64 -f bmc_reproduction/Containerfile.arm64 -t crt-bmc-r .
podman run --rm --platform linux/arm64 -v "$PWD:/review:ro" -w /review crt-bmc-r python3 bmc_reproduction/replay.py design --workers 2
```

`align_linux_lock.R` verifies the versions of 139 R package records against `renv.lock`. The host checkout can be mounted read-only; the entries execute the analysis in a separate temporary copy. Linux results can use the stated floating-point tolerances, and strict file identity can be requested on the native platform.

## Data and attribution

Ugandan parasite-rate survey records come from the Malaria Atlas Project through `malariaAtlas`, version 202406 of the data. `cache/map_pr_uganda.rds` and `cache/map_elev.rds` are the frozen inputs to the design engine. `data/map_uganda_sites_frozen_20260905.csv` lists the 57 eligible sites after aggregation and filtering. `supporting/data/` holds the WHO Yemen governorate cholera data from the Humanitarian Data Exchange (CC BY-IGO per its catalogue entry) and the Johns Hopkins CSSE Louisiana COVID-19 parish data. Citations and source links are in the manuscript and its bibliography. The fourth figure in Additional file 2 uses the archived AWS terrain display grid from the historical widget and 110 merged survey coordinates before the 57-site eligibility filter. Its 110 site markers are recomputed from the frozen survey, and the grid and elevations are read from the standalone `bmc_reproduction/terrain_display_grid.json` for offline rendering. `extract_terrain.py` derives that data-only file from the version 1.2.0 Plotly widget (the JSON records the original widget checksum). The four figures illustrate the specific study design and data.

The earlier version 1.2.0 deposit is available at https://doi.org/10.17605/OSF.IO/XPA4S. This locally assembled BMC version includes new analyses and a different manuscript. Original source terms and third-party notices continue to apply to the underlying data, Springer Nature class and bibliography style, and widget libraries.

### Replaying the exposure-adjusted mixed models in Additional file 4

From the package root, run the following command with a writable output directory outside the source tree. The optional worker count is bounded by the available logical CPUs. Windows uses one worker. Choose a count that leaves enough memory for the fitted models. All 162 exposure-adjusted cells of Table 4.4 retain the original full-grid indices, random seeds and 1,500 simulated trials per cell.

```sh
Rscript --vanilla bmc_reproduction/replay_af4_mixed.R ../af4-mixed-replay 2
```

For a smaller run, add a list such as `25,52,289,316,402,429` after the worker count. These six original grid rows span the three ICCs, three contamination strengths and both treatment targets. Each completed row is checked against all 21 stored fields at the historical four-decimal output precision. The program records input hashes, platform, BLAS and model-fitting package versions, saves a checkpoint after each matching row and verifies saved checkpoints when it resumes. A numerical disagreement saves the observed row and a field-by-field comparison under `mismatches/`. Only matching rows enter verified checkpoints, and integer fit counts must agree exactly. The program attempts every requested row and returns a failure if any differ. Omitting the list requests all 162 comparisons. A completed full run writes `verified_all_162.csv`. Resource requirements vary with the hardware and fitted model.

To check the published result after all 162 cells have run, use a fresh report directory. This command joins matching checkpoints and explicitly retained native fits by original grid row. Rejected or corrupted checkpoints cannot supply a missing fit.

```sh
Rscript --vanilla bmc_reproduction/verify_af4_mixed.R ../af4-mixed-replay ../af4-verification
```

For a quick independent check of the completed Linux arm64 replay, substitute `--archived-linux` for the replay directory. The included `af4_linux_results.csv` records the original indices, seeds, replicate counts, single-cell file hashes and all 21 observed fields. The checker verifies the release hashes, reconstructs each archived row and compares its outcomes with `supporting/PROPOSED_icc_objectives_MAP.csv`. It runs the original Table 4.4 calculation on the observed rows and checks the published TeX, producer summary and six coverage/rejection ranges in the supplement. The report includes `verdict.csv`, `raw_differences.csv`, the regenerated table, six manuscript range comparisons and a per-row hash index. Exit 0 requires agreement in every check. Exit 2 denotes raw differences with agreement in the published outputs. Exit 1 indicates an input, execution or published-output discrepancy. The archived Linux run has seven raw differences across six rows (four mixed-model biases and three RMSEs). All fit counts, published table rows and manuscript ranges agree.
