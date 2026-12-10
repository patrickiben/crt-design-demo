#!/bin/zsh
# Runs both steps of reframe_runs/design_survey_numbers/ in the package layout (Claude, Opus 5.5, 7 December 2026).
# Run it from any folder by giving its path; from the package root:
#   zsh reframe_runs/design_survey_numbers/run_all.zsh
# Both steps run from the package root and write only to out/ and logs/ of this folder. No simulation: design_inputs.R
# reads the cache and the design scripts of step2/ and fixes its one random draw with set.seed(3), so a rerun writes the
# same files byte for byte.
set -e
set -o pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cd ${0:A:h}/../..
if [[ ! -f reframe_runs/step2/icc_site_step2.R || ! -f cache/map_pr_uganda.rds || ! -f data/map_uganda_sites_frozen_20260905.csv ]]; then
  print -r -- "STOP: this script must sit in reframe_runs/design_survey_numbers/ of the package"
  exit 1
fi
log() { print -r -- "[$(date '+%Y-%m-%d %H:%M:%S %Z')] $*" }
mkdir -p reframe_runs/design_survey_numbers/out reframe_runs/design_survey_numbers/logs
log "1. design_inputs.R: survey records, site and cluster tilts, K8 complements, variance ratios, cluster sizes, weights"
Rscript --vanilla reframe_runs/design_survey_numbers/design_inputs.R > reframe_runs/design_survey_numbers/logs/design_inputs.log 2>&1
log "2. text_numbers.py: primary cells, site denominators, nearest neighbors, gravity pairs, sharp null, summary"
python3 -B reframe_runs/design_survey_numbers/text_numbers.py > reframe_runs/design_survey_numbers/logs/text_numbers.log 2>&1
log "done"
