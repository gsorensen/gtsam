#!/usr/bin/env bash
# Rate x rotation test on the simple S-turn path (generator profile
# simple_sturn: 120 s, level flight at 25 m/s, S-turns of +-25 deg/s from 20 s,
# GNSS outage at 60-90 s, 2 kHz truth with coning/sculling to the IMU rate).
# For each IMU rate in RATES and each roll-ramp time in RAMPS:
#   1. run_sim1.sh: MC_RUNS runs, FILTERS, lag 2 s, known heading (smoother
#      with GNSS and the outage),
#   2. DeadReckoningMC on the noise-free path of run 1 (0-120 s, DR_RUNS runs,
#      unbiased and with bias),
#   3. delete the input CSVs (the noise-free run-1 CSV is kept in dr/).
# The vibration is the mean over each IMU sample interval (VIB_AVG=1), so it
# does not alias at low IMU rates.
# Output: ROOT/hz<rate>_ramp<ramp>/{results,paper,dr,run.log}.
#
# Environment: ROOT (default /Volumes/T9/TAES/sim1_rate_rot), RATES
# (default "100 50 20 10"), RAMPS (default "1 0.5 0.25"), MC_RUNS (default
# 100), DR_RUNS (default 2000), FILTERS (default "gtsam brossard ours vanloan"),
# VIB_AVG (default 1).
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
TOP="${ROOT:-/Volumes/T9/TAES/sim1_rate_rot}"
RATES="${RATES:-100 50 20 10}"
RAMPS="${RAMPS:-1 0.5 0.25}"
MC_RUNS="${MC_RUNS:-100}"
DR_RUNS="${DR_RUNS:-2000}"
FILTERS="${FILTERS:-gtsam brossard ours vanloan}"
DR_BIN="$REPO/_build/programs/DeadReckoningMC"
VIB_AVG="${VIB_AVG:-1}"

for hz in $RATES; do
  for ramp in $RAMPS; do
    case_dir="$TOP/hz${hz}_ramp${ramp}"
    data="$case_dir/inputs"
    mkdir -p "$case_dir/dr"
    echo "=== $(date +%H:%M:%S) case ${hz} Hz, roll ramp ${ramp} s" >&2
    ROOT="$case_dir" DATA_DIR="$data" PROFILE=simple_sturn IMU_HZ="$hz" \
      IMU_SUB=$((2000 / hz)) TURN_RAMP="$ramp" MC_RUNS="$MC_RUNS" LAGS=2 \
      INITS=2,2,2 FILTERS="$FILTERS" KEEP_INPUTS=1 VIB_AVG="$VIB_AVG" \
      "$REPO/programs/scripts/run_sim1.sh" > "$case_dir/run.log" 2>&1 \
      || echo "WARN: run_sim1.sh failed for $case_dir (see run.log)" >&2
    clean="$data/takeoff_mems_01_${hz}Hz_aided_at_1Hz_cpp.csv"
    for b in 0 1; do
      "$DR_BIN" --csv "$clean" --t0 0 --t1 120 --runs "$DR_RUNS" --seed 7 \
        --bias "$b" --out "$case_dir/dr/dr_bias$b.tsv" \
        --trace "$case_dir/dr/dr_trace_bias$b.tsv" > "$case_dir/dr/dr_bias$b.log"
    done
    cp "$clean" "$case_dir/dr/"
    find "$data" -maxdepth 1 -name 'takeoff_mems_[0-9]*_cpp.csv' -delete
  done
done
echo "=== $(date +%H:%M:%S) done: $TOP" >&2
