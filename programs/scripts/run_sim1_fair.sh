#!/usr/bin/env bash
# Sim 1 fair comparison: Brossard as proposed (brossard covariance + simple
# increment, CB) against Ours-full (ours covariance + full increment, CB and
# GM) on the Sim 1 take-off with an unknown initial attitude (prior 2/2/90
# deg), lags 2 and 5 s.
# IMU_SUB sets the IMU generation (run_takeoff_mems_simulation.m, imu_sub):
#   1  : exact inverse of the full (ConstantBodyImu) increment, as Sim 1,
#   20 : 2 kHz truth, IMU = mean rate and specific force over each 100 Hz
#        interval, so neither increment model is exact (fair).
# PROFILE sets the flight: nominal (Sim 1) or abrupt (Sim 1b: turns of
# 20-30 deg/s with 1 s roll ramps, pull-ups and push-overs).
#   1. generate MC_RUNS input CSVs in DATA_DIR,
#   2. run the fixed-lag smoother: results and manifest in ROOT/results,
#   3. analyse (sim1_5_analysis.py; there "Brossard" = brossard + simple
#      increment and "Ours" = ours + full increment),
#   4. delete the input CSVs (KEEP_INPUTS=1 keeps them).
#
# Environment:
#   IMU_SUB   truth sub-steps per IMU sample (default 20)
#   PROFILE   nominal (default) | abrupt
#   MC_RUNS   Monte Carlo runs (default 100)
#   ROOT      storage root (default /Volumes/T9/TAES/sim1_fair_sub<IMU_SUB>,
#             sim1b_fair_sub<IMU_SUB> for PROFILE=abrupt)
#   DATA_DIR  input CSV dir (default parnav_ins_simulator/data/sim1_fair_inputs)
#   LAGS      smoother lags [s] (default "2 5")
#   MATLAB    MATLAB binary (default /Applications/MATLAB_R2025b.app/bin/matlab)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="${BIN:-$REPO/_build/programs/LongRangeFixedLagSmoother}"
SIM_DIR="${SIM_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/ins_mekf}"
IMU_SUB="${IMU_SUB:-20}"
PROFILE="${PROFILE:-nominal}"
MC_RUNS="${MC_RUNS:-100}"
SIM=sim1; [[ "$PROFILE" = abrupt ]] && SIM=sim1b
ROOT="${ROOT:-/Volumes/T9/TAES/${SIM}_fair_sub$IMU_SUB}"
DATA_DIR="${DATA_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/data/sim1_fair_inputs}"
MATLAB="${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}"
LAGS="${LAGS:-2 5}"
INIT="2,2,90"
TAG=sim1_fair_takeoff_mems
PREFIX=takeoff_mems
mkdir -p "$DATA_DIR" "$ROOT"

echo "=== sim1 fair: generate $MC_RUNS runs, imu_sub $IMU_SUB, profile $PROFILE" >&2
find "$DATA_DIR" -maxdepth 1 -name "${PREFIX}_[0-9]*_cpp.csv" -delete
(cd "$SIM_DIR" && "$MATLAB" -batch "num_mc_runs=$MC_RUNS; imu_sub=$IMU_SUB; \
profile='$PROFILE'; data_dir='$DATA_DIR'; run_takeoff_mems_simulation") 2>&1 \
  | { grep -v "^Saved \|Warning: Directory" || true; } | tee "$ROOT/generator.txt" >&2

echo "=== sim1 fair: run" >&2
rm -rf "$ROOT/results"; mkdir -p "$ROOT/results"
MANIFEST="$ROOT/results/manifest.tsv"; : > "$MANIFEST"
# label | bias | flags
filters=(
  "brossard|cb|--covmethod brossard --increment simple"
  "ours|cb|--covmethod ours --increment full"
  "ours|gm|--covmethod ours --increment full"
)
for lag in $LAGS; do
  sub="$ROOT/results/lag${lag}"; mkdir -p "$sub"
  echo "lag $lag s" >&2
  for r in $(seq 1 "$MC_RUNS"); do
    run=$(printf '%02d' "$r")
    f="$DATA_DIR/${PREFIX}_${run}_100Hz_noisy_biased_aided_at_1Hz_cpp.csv"
    for fl in "${filters[@]}"; do
      IFS='|' read -r label bias flags <<< "$fl"
      sfx="_${label}_run${run}"
      # shellcheck disable=SC2086
      "$BIN" --imu mems --input "$f" --run "$r" --init-from-truth \
        --gnss-sigma 1.5,3 --init-att-sigma "$INIT" --lag "$lag" \
        --full-cov --tag "$TAG" --bias "$bias" --preint se23 $flags \
        --output-dir "$sub/" --output-suffix "$sfx" \
        > "$sub/log_${label}_${bias}${sfx}.log" 2>&1 \
        || echo "FAIL: lag $lag run $run $label $bias" >&2 &
      printf '%s\t%s\t%s\t%s\t%s\n' "$lag" "$label" "$bias" "$run" \
        "$sub/longrange_${TAG}_${bias}_se23${sfx}.csv" >> "$MANIFEST"
    done
    wait
  done
done

echo "=== sim1 fair: analyse" >&2
"$REPO/.venv/bin/python" "$REPO/programs/scripts/sim1_5_analysis.py" "$MANIFEST" \
  --out-dir "$ROOT/results" --windows "0-20,20-80,80-300,300-600" \
  --phases "takeoff:0-80,flight:80-600" | tee "$ROOT/results/summary.txt"

if [[ "${KEEP_INPUTS:-0}" != 1 ]]; then
  echo "=== sim1 fair: delete input CSVs" >&2
  find "$DATA_DIR" -maxdepth 1 -name "${PREFIX}_[0-9]*_cpp.csv" -delete
fi
find "$ROOT" -name '._*' -delete   # macOS metadata files on exFAT
echo "Done. Results: $ROOT/results." >&2
