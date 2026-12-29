# Comparing Design and Analysis Strategies for Contamination Control in Spatial Cluster Randomized Trials

**Can a trial design reduce spillover and still lead to more false alarms?** At 57 survey locations in Uganda, a post hoc search for low-spillover assignments repeatedly put nearby sites in the same trial arm. With local risks correlated over a 50 km scale, an ordinary site-level test targeting 5% false positives raised false alarms in **13.1% of simulations** under the no-effect hypothesis.

The coordinates come from an archived survey. All interventions and outcomes are simulated. Try the v2 lab to see how spillover can reverse the apparent result even when the treatment effect stays fixed. The [reproduction guide](reproduction/README.md) covers the statistical comparisons.

**[YouTube tutorial](https://youtu.be/QWviWLJDFaE)** · **[Educational companion (PDF)](https://github.com/patrickiben/crt-design-demo/blob/main/education/COMPANION.pdf)** · [Interactive demo](https://patrickiben.github.io/patrickiben/studies/trials/) · [Chapters and transcript](https://patrickiben.github.io/patrickiben/studies/trials/transcript.html)

<a href="https://youtu.be/QWviWLJDFaE"><img src="https://raw.githubusercontent.com/patrickiben/patrickiben/main/docs/studies/trials/cover.png" width="448" alt="Watch Better Estimates, More False Alarms? A Study of Spatial Trials"></a>

[Read the paper (PDF)](manuscript/CRT_HSORM_manuscript_sn.pdf) · [Study guide (PDF)](education/STUDY_GUIDE.pdf) · [Open the v2 lab](https://patrickiben.github.io/crt-design-demo/education/CRT_HSORM_Interactive_Lab.html) · [Original v1 design console](https://patrickiben.github.io/crt-design-demo/)

## Manuscript and versions

> Iben P. *Comparing design and analysis strategies for contamination control in spatial cluster randomized trials: a simulation study using archived Ugandan survey coordinates.* Reworked v2 manuscript submitted to *Health Services and Outcomes Research Methodology* (8 December 2026; technical checks cleared, with editor).

Earlier v1 preprint (submitted to *Statistics in Medicine* on 19 October 2026, declined after peer review on 18 November 2026): [doi:10.5281/zenodo.23486177](https://doi.org/10.5281/zenodo.23486177) ([concept DOI](https://doi.org/10.5281/zenodo.23486176)) · Historical v1.2 OSF archive: [doi:10.17605/OSF.IO/XPA4S](https://doi.org/10.17605/OSF.IO/XPA4S) · [Manuscript -> code -> demo map](https://github.com/patrickiben/patrickiben/blob/main/RESEARCH_MAP.md). Spatial exposure and spillover concepts from this study are also adapted in [Coastal Water Resilience](https://patrickiben.github.io/public-data-consoles/consoles/coastal-water-resilience/).

## What Changed in the December 2026 Rework

Following peer review of the 84-page v1 draft, the study was rebuilt from the ground up into a focused 43-page methodological simulation study comparing allocation and analysis choices head-to-head on 57 archived Ugandan Malaria Atlas Project (MAP 202406) survey coordinates against one shared conditional estimand (the mean within-site log odds ratio at zero cross-arm exposure, holding baseline and latent site risk fixed):

- **Between-site and spatially shared risk:** Primary comparisons use latent intraclass correlation `0.05` (`sigma^2 = 0.173`) under independent risk and spatially correlated Gaussian fields at `10 km` and `50 km`.
- **Site vs. whole-cluster RMSE crossover:** Without contamination, original site strategies have lower RMSE. At moderate contamination (`c = 0.35`), whole-cluster allocation analyzed by cluster ANCOVA has lower bias and RMSE across all nine cluster pools (`K = 8, 12, 16`); with fair arm labels and paired assays counted once in outcome denominators, interpolated RMSE crossovers span `0.10` to `0.26` (`0.096` to `0.271` across eight rebuilt design catalogs).
- **The optimization-inference trap:** A post hoc local search for balanced, low-exposure site assignments shifts crossovers to `0.35` to `0.57` (`0.31` to `0.98` across eight candidate sets; five above `0.8` unsupported up to `1.0`), but induces hidden co-assignment clustering (`11` always-paired sites; `95.2%` co-assignment within `5 km`). Under shared spatial risk, its ordinary `5%` site test rejects the sharp null in `9.5%` (`10 km`) and `13.1%` (`50 km`) of trials, with `95%` interval coverage dropping to `75.7%` and `71.7%` at `c = 0.35`. Under exponential decay at `10 km`, every cluster pool again beats the searched site design under independent and `10 km` shared risk.
- **Arm-label tilt, two-stage attenuation, and full self-audit:** Online Resources 1 to 4 document the algebraic proof of arm-label tilt and the complementary-pair fair-coin rule, the audit of all ten metrics in the original composite score (exposing that Variational Free Energy scored the partition rather than the allocation), the algebraic mechanism by which Hayes and Moulton's two-stage residual analysis shrinks effects relative to cluster ANCOVA, paired-assay provenance checks (`Nsobya et al. 2021`, `Wanzirah et al. 2015`), kernel misspecification, 22 mass configurations, and Yemen/Louisiana site checks.

All geographic coordinates and baseline survey/surveillance counts are dated public observations; connectivity and exposure are modeled from them, and all trial assignments, interventions, and outcomes are simulated. No private trial data were used.

## Submitted Manuscript and Online Resources (`manuscript/`, `online_resources/`)

- **[Main Manuscript PDF (43 pp, Springer Nature `sn-jnl` + `sn-basic`, 0 warnings)](manuscript/CRT_HSORM_manuscript_sn.pdf)** | [Canonical LaTeX](manuscript/CRT_HSORM_manuscript.tex) | [Journal LaTeX](manuscript/CRT_HSORM_manuscript_sn.tex) | [Verified BibTeX](manuscript/HSORM_verified_references.bib)
- **[Online Resource 1 (`ESM_1.pdf`, 20 pp)](online_resources/ESM_1.pdf):** Methods detail, survey provenance, estimand, variance derivation, arm-label tilt correction, direct crossover simulations, MCSEs, and test calibration ([TeX](online_resources/ESM_1.tex)).
- **[Online Resource 2 (`ESM_2.pdf`, 17 pp)](online_resources/ESM_2.pdf):** The design engine, ten-metric composite score definitions, weights, and disclosed metric defects ([TeX](online_resources/ESM_2.tex)).
- **[Online Resource 3 (`ESM_3.pdf`, 6 pp)](online_resources/ESM_3.pdf):** Two-stage cluster-residual analysis versus cluster ANCOVA on matched simulated trials and algebraic shrinkage derivation ([TeX](online_resources/ESM_3.tex)).
- **[Online Resource 4 (`ESM_4.pdf`, 15 pp)](online_resources/ESM_4.pdf):** Robustness checks (arm-label corrections, exposure adjustment under cluster variance, alternative kernels and masses, exclusions, allocation pools, and Yemen/Louisiana checks) ([TeX](online_resources/ESM_4.tex)).

## Complete Reproducibility Package (`reproduction/`)

`reproduction/` contains the exact, bit-verified merged contents of submitted Online Resources 5 and 6 (`ESM_5.zip` + `ESM_6.zip`, `738` tracked files, `0` modifications): all R, C++/Rcpp, and Python simulation scripts, cached public inputs (`MAP 202406`, `HDX Yemen`, `JHU COVID-19`), `renv.lock`, original simulation outputs, extended crossover/catalog/calibration/kernel runs, and the result index ([`reproduction/reframe_runs/README.md`](reproduction/reframe_runs/README.md)).

### Cryptographic Verification and Replay

```bash
# Verify top-level manuscript, Online Resources, and educational deliverables
shasum -a 256 -c SHA256SUMS.txt

# Verify all 738 files in the submitted Online Resources 5 + 6 archive
cd reproduction && shasum -a 256 -c MANIFEST_sha256.txt

# Replay individual components (Python >= 3.9, R 4.6.0 + renv.lock)
python3 bmc_reproduction/replay.py calibration --byte-identical
python3 bmc_reproduction/replay.py tables --workers 2
python3 bmc_reproduction/replay.py crossover --workers 2
python3 bmc_reproduction/replay.py design
```

See [`reproduction/README.md`](reproduction/README.md) for the full list of replay targets (`figures`, `published-primary`, `primary`, `build`) and system library requirements (`GDAL`, `GEOS`, `PROJ`, `udunits2`, C++ compiler).

## Educational Companion Suite (`education/`, 285 Pages + Live Lab)

Locked to `manuscript/CRT_HSORM_manuscript.tex` (`SHA-256: 1e95d041df3f...`), covering 100% of the reworked manuscript (`90` passage-by-passage entries, `49,536` words, ordinary-language Flesch-Kincaid grade `7.09`, max sentence `26` words, `0` automated gate errors; 5 human sign-off rows remain `PENDING` and are disclosed transparently in [`education/G14_MANIFEST.json`](education/G14_MANIFEST.json) and [`education/g14_gate_receipt_2026-12-09.json`](education/g14_gate_receipt_2026-12-09.json)):

- **[Concise Study Guide, 12-Item Assessment & 118-Entry Index (PDF, 10 pp)](education/STUDY_GUIDE.pdf)** | [Markdown](education/STUDY_GUIDE.md)
- **[Complete 90-Passage Companion (PDF, 98 pp)](education/COMPANION.pdf)** | [Markdown](education/COMPANION.md)
- **[Interleaved Manuscript + Companion Edition (PDF, 129 pp)](education/CRT_HSORM_Companion_Interleaved.pdf)**
- **[Online Resources 1-4 Companion (PDF, 30 pp, 28 entries)](education/CRT_HSORM_Online_Resources_Companion.pdf)** | [Markdown](education/CRT_HSORM_Online_Resources_Companion.md)
- **[Seminar Slide Deck (PDF, 18 slides)](education/CRT_HSORM_Slides.pdf)**
- **[Interactive Eq. (3) Contamination Explorer & Quiz (HTML5)](https://patrickiben.github.io/crt-design-demo/education/CRT_HSORM_Interactive_Lab.html)** ([source](education/CRT_HSORM_Interactive_Lab.html))

See [`education/README.md`](education/README.md) for reading routes, provenance, and artifact checksums.

## Browser Consoles and Smoke Checks

- **[v1 Design Engine Console (`index.html`)](https://patrickiben.github.io/crt-design-demo/):** Self-contained JavaScript port of the v1 design engine and zero-variance (`sigma = 0`) benchmark on the 57 Ugandan MAP sites, kept live with zero build step and zero external requests.
- **[v2 Interactive Lab (`education/CRT_HSORM_Interactive_Lab.html`)](https://patrickiben.github.io/crt-design-demo/education/CRT_HSORM_Interactive_Lab.html):** Self-contained offline explorer of Equation (3) contamination attenuation/reversal (`c * s_i > 1/2`), fair-coin arm labeling, 12-item assessment, and 118-entry companion index.

Run the offline Playwright browser smoke suite locally:

```bash
npm ci
npx playwright install --only-shell chromium
npm test
```

GitHub Actions (`.github/workflows/smoke.yml`) executes this check on every push.

## Code License and Third-Party Material

Original project code is licensed under [MIT](LICENSE), copyright 2026 Patrick Iben. Third-party files, including the Springer Nature LaTeX template (`manuscript/sn-jnl.cls`, `manuscript/sn-basic.bst`), public datasets (`Malaria Atlas Project`, `HDX / WHO Yemen`, `Johns Hopkins University COVID-19`), R packages, and fonts retain their respective licenses and terms and are not relicensed by `LICENSE`.
