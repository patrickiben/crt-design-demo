# Educational Companion Suite (December 2026 HSORM v2 Edition)

This directory contains the complete multimodal educational suite locked to the reworked manuscript [`manuscript/CRT_HSORM_manuscript.tex`](../manuscript/CRT_HSORM_manuscript.tex) (`SHA-256: 1e95d041df3ff1b54e5cceaff5e666128d63951e7f2211a6419c601251e784db`) and compiled submission proof [`manuscript/CRT_HSORM_manuscript_sn.pdf`](../manuscript/CRT_HSORM_manuscript_sn.pdf) (43 pages).

## Choose Your Entry Point

| Deliverable | Read online | Download | Scope |
|---|---|---|---|
| **Concise Study Guide** | [STUDY_GUIDE.md](STUDY_GUIDE.md) | [STUDY_GUIDE.pdf](STUDY_GUIDE.pdf) (10 pp) | Core roadmap, Equation (3) mental model, key numbers, 12-item assessment with answer key, and 118-entry index. |
| **Complete Manuscript Companion** | [COMPANION.md](COMPANION.md) | [COMPANION.pdf](COMPANION.pdf) (98 pp) | All 90 passage-by-passage entries (`49,536` words; ordinary-language FK grade `7.09`, max sentence `26` words). |
| **Interleaved Edition** | n/a | [CRT_HSORM_Companion_Interleaved.pdf](CRT_HSORM_Companion_Interleaved.pdf) (129 pp) | Framed original manuscript passages printed directly above each matching plain-language entry. |
| **Online Resources 1-4 Companion** | [CRT_HSORM_Online_Resources_Companion.md](CRT_HSORM_Online_Resources_Companion.md) | [CRT_HSORM_Online_Resources_Companion.pdf](CRT_HSORM_Online_Resources_Companion.pdf) (30 pp) | 28 passage-by-passage entries (`15,525` words) walking through `ESM_1.pdf` through `ESM_4.pdf`. |
| **Seminar Slide Deck** | n/a | [CRT_HSORM_Slides.pdf](CRT_HSORM_Slides.pdf) (18 slides) | Structured visual overview of the estimand, bias-variance-inference trade-off, and design rules. |
| **Interactive Eq. (3) Lab** | [Live on GitHub Pages](https://patrickiben.github.io/crt-design-demo/education/CRT_HSORM_Interactive_Lab.html) | [CRT_HSORM_Interactive_Lab.html](CRT_HSORM_Interactive_Lab.html) | Offline HTML5 explorer of Equation (3) contamination blending, reversal threshold, 12-item quiz, and 118-entry lookup. |

## Recommended Reading Route

1. Start with **STUDY_GUIDE.pdf** for the big picture and the 12-item self-check.
2. Open the **[Interactive Eq. (3) Lab](https://patrickiben.github.io/crt-design-demo/education/CRT_HSORM_Interactive_Lab.html)** to experiment directly with contamination strength $c$, saturated exposure $s_i$, and the contrast-reversal threshold ($c s_i > 1/2$, possible above $c \approx 0.58$).
3. Read **COMPANION.pdf** (or **CRT_HSORM_Companion_Interleaved.pdf**) alongside the submitted manuscript for a complete, non-jargon walkthrough of every equation, table, design-catalog sensitivity, and calibration result.
4. Use **CRT_HSORM_Online_Resources_Companion.pdf** for the algebraic derivations (arm-label tilt identity, two-stage shrinkage, and the ten-metric composite audit).

## Provenance and Automated Gate Status

- **Source lock:** [`G14_MANIFEST.json`](G14_MANIFEST.json) locks all 90 main entries, 65/65 tracked manuscript claims, 12/12 load-bearing claims, 19 jargon terms, and 0 unaccounted non-blank manuscript lines directly to `manuscript/CRT_HSORM_manuscript.tex` (`1e95d041df3f...`).
- **Automated gate receipt:** [`g14_gate_receipt_2026-12-09.json`](g14_gate_receipt_2026-12-09.json) records exit code `2` (`G14 PARTIAL`, `0` automated errors). Five strictly human sign-off checks (independent claim review, audience plain-language sign-off, multimodal semantic-equivalence QA, transfer-assessment scoring, and final human transfer verdict) remain `PENDING` and are disclosed openly here and inside the manifest.
- **Artifact checksums:** Listed in [`ARTIFACTS.json`](ARTIFACTS.json) and top-level [`SHA256SUMS.txt`](../SHA256SUMS.txt).
