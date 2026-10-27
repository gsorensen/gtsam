#!/usr/bin/env bash
# Sim 1.5 of the paper: the Sim 1 take-off (run_takeoff_mems_simulation.m,
# same seeds) with an unknown initial attitude (prior 2/2/90 deg). It compares
# the SE_2(3) process-noise methods {brossard, ours, vanloan}, all with the
# full (constant-body-IMU) increment, x {CB,GM} x smoother lags.
#   1. generate MC_RUNS input CSVs in DATA_DIR (skipped if they exist),
#   2. run the fixed-lag smoother: results and manifest in ROOT/results,
#   3. analyse (sim1_5_analysis.py): summaries and figures in ROOT/results,
#   4. delete the input CSVs (KEEP_INPUTS=1 keeps them).
#
# Environment:
#   MC_RUNS   Monte Carlo runs (default 100)
#   ROOT      storage root (default /Volumes/T9/TAES/sim1_5)
#   DATA_DIR  input CSV dir (default parnav_ins_simulator/data/sim1_inputs)
#   LAGS      smoother lags [s] (default "2 5")
#   MATLAB    MATLAB binary (default /Applications/MATLAB_R2025b.app/bin/matlab)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="${BIN:-$REPO/_build/programs/LongRangeFixedLagSmoother}"
SIM_DIR="${SIM_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/ins_mekf}"
MC_RUNS="${MC_RUNS:-100}"
ROOT="${ROOT:-/Volumes/T9/TAES/sim1_5}"
DATA_DIR="${DATA_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/data/sim1_inputs}"
MATLAB="${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}"
LAGS="${LAGS:-2 5}"
INIT="2,2,90"
TAG=sim1_5_takeoff_mems
PREFIX=takeoff_mems
mkdir -p "$DATA_DIR"

n=$(find "$DATA_DIR" -maxdepth 1 \
  -name "${PREFIX}_[0-9]*_100Hz_noisy_biased_aided_at_1Hz_cpp.csv" | wc -l | tr -d ' ')
if [[ "$n" -lt "$MC_RUNS" ]]; then
  echo "=== sim1.5: generate $MC_RUNS runs" >&2
  (cd "$SIM_DIR" && "$MATLAB" -batch "num_mc_runs=$MC_RUNS; data_dir='$DATA_DIR'; \
run_takeoff_mems_simulation") 2>&1 | { grep -v "^Saved \|Warning: Directory" || true; } >&2
fi

echo "=== sim1.5: run" >&2
rm -rf "$ROOT/results"; mkdir -p "$ROOT/results"
MANIFEST="$ROOT/results/manifest.tsv"; : > "$MANIFEST"
for lag in $LAGS; do
  sub="$ROOT/results/lag${lag}"; mkdir -p "$sub"
  echo "lag $lag s" >&2
  for r in $(seq 1 "$MC_RUNS"); do
    run=$(printf '%02d' "$r")
    f="$DATA_DIR/${PREFIX}_${run}_100Hz_noisy_biased_aided_at_1Hz_cpp.csv"
    for method in brossard ours vanloan; do
      for bias in cb gm; do
        sfx="_${method}_run${run}"
        "$BIN" --imu mems --input "$f" --run "$r" --init-from-truth \
          --gnss-sigma 1.5,3 --init-att-sigma "$INIT" --lag "$lag" \
          --full-cov --tag "$TAG" --bias "$bias" \
          --preint se23 --covmethod "$method" --increment full \
          --output-dir "$sub/" --output-suffix "$sfx" \
          > "$sub/log_${method}_${bias}${sfx}.log" 2>&1 \
          || echo "FAIL: lag $lag run $run $method $bias" >&2 &
        printf '%s\t%s\t%s\t%s\t%s\n' "$lag" "$method" "$bias" "$run" \
          "$sub/longrange_${TAG}_${bias}_se23${sfx}.csv" >> "$MANIFEST"
      done
    done
    wait
  done
done

echo "=== sim1.5: analyse" >&2
"$REPO/.venv/bin/python" "$REPO/programs/scripts/sim1_5_analysis.py" "$MANIFEST" \
  --out-dir "$ROOT/results" --windows "0-20,20-80,80-300,300-600" \
  --phases "takeoff:0-80,flight:80-600" | tee "$ROOT/results/summary.txt"

if [[ "${KEEP_INPUTS:-0}" != 1 ]]; then
  echo "=== sim1.5: delete input CSVs" >&2
  find "$DATA_DIR" -maxdepth 1 -name "${PREFIX}_[0-9]*_cpp.csv" -delete
fi
find "$ROOT" -name '._*' -delete   # macOS metadata files on exFAT
echo "Done. Results: $ROOT/results." >&2
