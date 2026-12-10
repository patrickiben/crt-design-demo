#!/bin/zsh
# Runs every step of stronger_designs/candidate_spread/ and of crossover_check/with_balance_only/ in the package
# layout (Claude, Opus 5.5, 7 December 2026). Run it from any folder by giving its path; from reframe_runs/:
#   zsh stronger_designs/candidate_spread/run_all.zsh
# It works in this folder and in ../../crossover_check/with_balance_only/ only, runs at most four R worker processes
# at once, and prints a time stamp at every step. Each step writes its log to logs/ (the crossover rerun to its own
# folder). The seeds are fixed in the scripts, so a rerun reproduces every output except the timings in the logs; the
# number of workers does not change them.
set -e
set -o pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cd ${0:A:h}
if [[ ! -f ../stronger.R || ! -f ../../crossover_check/run.R || ! -f ../../seed_stability/inputs.R ]]; then
  print -r -- "STOP: this script must sit in reframe_runs/stronger_designs/candidate_spread/ of the package"
  exit 1
fi
log() { print -r -- "[$(date '+%Y-%m-%d %H:%M:%S %Z')] $*" }
mkdir -p candidate_sets rebuilt_catalogs designs calibration logs

# 1. Eight candidate sets, cluster pools as published
log "1. replicate.R: the searched design on eight candidate sets at c = 0.35, 400 batches"
Rscript --vanilla replicate.R candidate_sets 4 > logs/replicate.log 2>&1
log "2. crossings_redraw.R: the same designs on the 29-strength grid, 100 batches"
Rscript --vanilla crossings_redraw.R candidate_sets 4 > logs/crossings_redraw.log 2>&1
Rscript --vanilla crossings_summary.R candidate_sets ../grid > logs/crossings_summary.log 2>&1
log "3. spread_table.R and the number files for the candidate sets"
Rscript --vanilla spread_table.R candidate_sets ../grid . > logs/spread_table.log 2>&1
python3 -B make_operands.py . ../grid/crossings.csv > logs/make_operands.log 2>&1
python3 -B simpler_rules_operands.py .. . > logs/simpler_rules_operands.log 2>&1
python3 -B trend_check.py . > logs/trend_check.log 2>&1

# 2. Eight rebuilt design catalogs (seed_stability/), site and cluster designs both rebuilt
log "4. partB_fresh.R: the searched design in eight rebuilt catalogs at c = 0.35, 400 batches"
Rscript --vanilla partB_fresh.R rebuilt_catalogs 4 > logs/partB_fresh.log 2>&1
Rscript --vanilla summ_fresh.R partB_fresh ../../.. rebuilt_catalogs > logs/summ_fresh.log 2>&1
log "5. partB_crossings.R: the same designs on the 29-strength grid, 100 batches"
Rscript --vanilla partB_crossings.R rebuilt_catalogs 4 > logs/partB_crossings.log 2>&1
Rscript --vanilla partB_crossings_summary.R rebuilt_catalogs ../grid > logs/partB_crossings_summary.log 2>&1

# 3. The 16 searched designs as allocation tables, and the calibration of their site tests
log "6. build_designs.R: allocation tables of the 16 searched designs"
Rscript --vanilla build_designs.R designs > logs/build_designs.log 2>&1
log "7. calib_by_set.R on the 15 designs other than the original (whose calibration is ../calibration/), four at a time"
print -l "A_101 1000" "A_202 2000" "A_303 3000" "A_404 4000" "A_505 5000" "A_606 6000" "A_707 7000" \
         "B_cat1 11000" "B_cat2 12000" "B_cat3 13000" "B_cat4 14000" "B_cat5 15000" "B_cat6 16000" "B_cat7 17000" "B_cat8 18000" \
  | xargs -P 4 -L 1 zsh -c 'Rscript --vanilla calib_by_set.R production calibration/$0 designs/${0}_site_allocations.csv $1 > logs/calibration_$0.log 2>&1'

# 4. The direct comparison with selection for balance alone added (run from crossover_check/, as run.R is)
log "8. crossover_check/with_balance_only: run_with_CR.R (200 pairs, 100 batches, three workers) and summarise_with_CR.R"
( cd ../../crossover_check \
  && Rscript --vanilla with_balance_only/run_with_CR.R production 200 100 3 > with_balance_only/run_with_CR.log 2>&1 \
  && Rscript --vanilla with_balance_only/summarise_with_CR.R production > with_balance_only/summarise_with_CR.log 2>&1 \
  && gzip -n -f with_balance_only/production_batches_with_CR.csv )

# 5. Summaries and the number files for the 7 December text
log "9. summarize_open_items.py and make_open_item_operands.py"
python3 -B summarize_open_items.py . ../.. > logs/summarize_open_items.log 2>&1
python3 -B make_open_item_operands.py . ../.. > logs/make_open_item_operands.log 2>&1
log "all steps done"
