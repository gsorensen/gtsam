#!/usr/bin/env bash
# Sim 2.5 of the paper: the Sim 2 long-range flight (ECEF, FOG IMU, GNSS at
# 1 Hz, outages of 60/120/300/600 s, one IMU factor across each outage) for
# the SE_2(3) process-noise methods {brossard, ours, vanloan}, all with the
# full (constant-body-IMU) increment, x {CB,GM}.
#   1. generate MC_RUNS input CSVs in DATA_DIR (run_longrange_ecef_simulation.m,
#      same seeds as Sim 2; about 16 GB for 100 runs; skipped if they exist),
#   2. run the fixed-lag smoother: results and manifest in ROOT/results,
#   3. analyse: RMSE tables (longrange_table.py), outage consistency
#      (longrange_consistency.py) and NEES in the outages (sim2_5_analysis.py),
#   4. delete the input CSVs (KEEP_INPUTS=1 keeps them).
#
# Environment:
#   MC_RUNS   Monte Carlo runs (default 100)
#   ROOT      storage root (default /Volumes/T9/TAES/sim2_5)
#   DATA_DIR  input CSV dir (default parnav_ins_simulator/data)
#   MATLAB    MATLAB binary (default /Applications/MATLAB_R2025b.app/bin/matlab)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="${BIN:-$REPO/_build/programs/LongRangeFixedLagSmoother}"
SIM_DIR="${SIM_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/ins_mekf}"
MC_RUNS="${MC_RUNS:-100}"
ROOT="${ROOT:-/Volumes/T9/TAES/sim2_5}"
DATA_DIR="${DATA_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/data}"
MATLAB="${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}"
DTAG=fog_nom_gnss_ecef   # input file tag of Sim 2
PY="$REPO/.venv/bin/python"
mkdir -p "$DATA_DIR"

n=$(find "$DATA_DIR" -maxdepth 1 \
  -name "longrange_${DTAG}_[0-9]*_100Hz_noisy_biased_aided_at_1Hz_cpp.csv" | wc -l | tr -d ' ')
if [[ "$n" -lt "$MC_RUNS" ]]; then
  need_gb=$(( MC_RUNS * 16 / 100 + 1 ))
  free_gb=$(df -g "$DATA_DIR" | awk 'NR==2 {print $4}')
  (( free_gb > need_gb )) || { echo "need ~${need_gb} GB, only ${free_gb} GB free" >&2; exit 1; }
  echo "=== sim2.5: generate $MC_RUNS runs" >&2
  mkdir -p "$ROOT/figures_flight"
  (cd "$SIM_DIR" && "$MATLAB" -batch "manoeuvre_mode='nominal'; imu_grades={'fog'}; \
aiding='gnss'; num_mc_runs=$MC_RUNS; data_dir='$DATA_DIR'; \
fig_dir='$ROOT/figures_flight'; save_figures=false; \
run_longrange_ecef_simulation") 2>&1 | { grep -v "^Saved .*_noisy_biased" || true; } >&2
fi

echo "=== sim2.5: run" >&2
OUT="$ROOT/results"
rm -rf "$OUT"; mkdir -p "$OUT"
MANIFEST="$OUT/manifest.tsv"; : > "$MANIFEST"
for r in $(seq 1 "$MC_RUNS"); do
  run=$(printf '%02d' "$r")
  echo "run $run/$MC_RUNS" >&2
  for method in brossard ours vanloan; do
    for bias in cb gm; do
      sfx="_${method}_run${run}"
      "$BIN" --imu fog --profile nominal --data-dir "$DATA_DIR" --run "$r" \
        --preint se23 --bias "$bias" --covmethod "$method" --increment full \
        --aiding-source gnss --frame ecef --full-cov --init-from-truth \
        --output-dir "$OUT/" --output-suffix "$sfx" \
        > "$OUT/log_${bias}_se23${sfx}.log" 2>&1 \
        || echo "FAIL: run $run $method $bias" >&2 &
      printf '%s\t%s\t%s\t%s\t%s\n' "$run" SE23 "$bias" "$method" \
        "$OUT/longrange_${DTAG}_${bias}_se23${sfx}.csv" >> "$MANIFEST"
    done
  done
  wait
done

echo "=== sim2.5: analyse" >&2
{
  "$PY" "$REPO/programs/scripts/longrange_table.py" "$MANIFEST" --tag "$DTAG"
  "$PY" "$REPO/programs/scripts/longrange_consistency.py" "$MANIFEST"
  "$PY" "$REPO/programs/scripts/sim2_5_analysis.py" "$MANIFEST" --out-dir "$OUT"
} | tee "$OUT/summary.txt"

if [[ "${KEEP_INPUTS:-0}" != 1 ]]; then
  echo "=== sim2.5: delete input CSVs" >&2
  find "$DATA_DIR" -maxdepth 1 -name "longrange_${DTAG}_[0-9]*_cpp.csv" -delete
fi
find "$ROOT" -name '._*' -delete   # macOS metadata files on exFAT
echo "Done. Results: $OUT." >&2
