#!/bin/zsh
# Control for calib_by_set.R (Claude, Opus 5.5, 7 December 2026). Run on the published allocation table
# ../grid/site_allocations.csv with seed offset 0, it must reproduce ../calibration/rates.csv, latent_variance.csv,
# geometry.csv and table.tex byte for byte, as it did with the software named in README.md; another R build or BLAS
# can change the last digits. It works in a temporary folder and writes nothing in the package. Run it from any
# folder by giving its path; from reframe_runs/:  zsh stronger_designs/candidate_spread/check_calibration_control.zsh
set -e
set -o pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cd ${0:A:h}
tmp=$(mktemp -d)
trap 'rm -rf $tmp' EXIT
Rscript --vanilla calib_by_set.R production $tmp/control ../grid/site_allocations.csv 0 > $tmp/control.log 2>&1 \
  || { cat $tmp/control.log; exit 1 }
for f in rates.csv latent_variance.csv geometry.csv table.tex; do
  cmp $tmp/control/$f ../calibration/$f
  print -r -- "$f: equal to ../calibration/$f byte for byte"
done
