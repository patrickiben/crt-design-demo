#!/bin/zsh
# 2026-12-02. Step 4: the five cluster runs, one after another, each capped at about twice its expected time, then the exact
# comparison of every old column. Progress: one line per finished cell in step4/out/log_<run>.txt; this file's own log is
# step4/out/log_run_all.txt.
# The two paths below were absolute when this ran (the working folder of the revision, and the cache of the deposited
# package, identical to cache/ here). They now come from this file's location; set PKG or CCR_CACHE to override.
set -eu
RUNS="${0:A:h:h}"; PKG="${PKG:-${RUNS:h}}"
cd "$RUNS"
export CCR_CACHE="${CCR_CACHE:-$PKG/cache}" CCR_OUT=step4/out CCR_CORES="${CCR_CORES:-12}" NREP=1500 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
run() { local name=$1 vs=$2 cells=$3 rng=$4 cap=$5
  echo "=== $name start $(date '+%H:%M:%S') (cap $cap s)"
  local exitcode=0
  CCR_VARSTRUCT=$vs CCR_CELLS=$cells CCR_RANGE_KM=$rng perl -e "alarm $cap; exec @ARGV" Rscript step4/icc_objectives_step4.R > step4/out/log_$name.txt 2>&1 || exitcode=$?
  echo "=== $name exit $exitcode at $(date '+%H:%M:%S'); $(tail -1 step4/out/log_$name.txt | cut -c1-120)"
  return "$exitcode" }
echo "started $(date '+%Y-%m-%d %H:%M:%S %Z')"
run ladder site ladder NA 1100
run c0 site c0 NA 500
run panel site panel NA 800
run spatial10 spatial spatial 10 900
run spatial50 spatial spatial 50 900
echo "=== comparisons of old columns"
cmp() { Rscript step4/compare_old_columns.R "$1" "$2" }
cmp step1/out/step1_icc_objectives_site_ladder_nrep1500.csv step4/out/step4_cluster_site_ladder_rangenone_nrep1500.csv
cmp step3/out/step3_cluster_site_c0_rangenone_nrep1500.csv step4/out/step4_cluster_site_c0_rangenone_nrep1500.csv
cmp step3/out/step3_cluster_site_panel_rangenone_nrep1500.csv step4/out/step4_cluster_site_panel_rangenone_nrep1500.csv
cmp step2/out/step2_cluster_spatial_spatial_range10_nrep1500.csv step4/out/step4_cluster_spatial_spatial_range10_nrep1500.csv
cmp step2/out/step2_cluster_spatial_spatial_range50_nrep1500.csv step4/out/step4_cluster_spatial_spatial_range50_nrep1500.csv
echo "finished $(date '+%Y-%m-%d %H:%M:%S %Z')"
