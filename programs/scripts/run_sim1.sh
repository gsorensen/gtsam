#!/usr/bin/env bash
# Sim 1 of the paper: take-off with a MEMS IMU (STIM300 class) in a flat
# local NED frame (run_takeoff_mems_simulation.m: ground roll from rest at
# t = 0, climb to 150 m, manoeuvres; 10 min; GNSS 1 Hz; no static phase). {SE3,SE23} x {CB,GM} x
# smoother lags x unknown/known initial heading (prior 2/2/90 and 2/2/2 deg).
#   1. generate MC_RUNS input CSVs in DATA_DIR,
#   2. run the fixed-lag smoother on them and analyse (run_mems_short.sh): results in ROOT/results
#      (manifest, CSVs, covariance_summary.tsv/.txt, rmse_summary.tsv),
#   3. paper files: LaTeX RMSE tables (full flight and the phases takeoff
#      0-80 s, flight 80-600 s; compact sim1_rmse.tex from paper_tables.py)
#      in ROOT/paper/tables, figures (yaw
#      error, attitude NEES, yaw convergence; plot_mems_heading_ml) in
#      ROOT/paper/figures,
#   4. delete the input CSVs (KEEP_INPUTS=1 keeps them).
#
# Environment:
#   MC_RUNS   Monte Carlo runs (default 20)
#   ROOT      storage root (default /Volumes/T9/TAES/sim1)
#   DATA_DIR  input CSV dir (default parnav_ins_simulator/data/sim1_inputs)
#   LAGS      smoother lags [s] (default "2 5 10")
#   MATLAB    MATLAB binary (default /Applications/MATLAB_R2025b.app/bin/matlab)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SIM_DIR="${SIM_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/ins_mekf}"
MC_RUNS="${MC_RUNS:-20}"
ROOT="${ROOT:-/Volumes/T9/TAES/sim1}"
DATA_DIR="${DATA_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/data/sim1_inputs}"
MATLAB="${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}"
TAG=sim1_takeoff_mems
mkdir -p "$DATA_DIR" "$ROOT/results" "$ROOT/paper/tables" "$ROOT/paper/figures"

echo "=== sim1: generate $MC_RUNS runs" >&2
(cd "$SIM_DIR" && "$MATLAB" -batch "num_mc_runs=$MC_RUNS; data_dir='$DATA_DIR'; \
run_takeoff_mems_simulation") 2>&1 | { grep -v "^Saved \|Warning: Directory" || true; } >&2

echo "=== sim1: run and analyse" >&2
rm -rf "$ROOT/results"; mkdir -p "$ROOT/results"
DATA_DIR="$DATA_DIR" OUT="$ROOT/results" RUNS="$MC_RUNS" LAGS="${LAGS:-2 5 10}" \
  DATA_PREFIX=takeoff_mems TAG="$TAG" WINDOWS="0-20,20-80,80-300,300-600" \
  PHASES="takeoff:0-80,flight:80-600" \
  TABLE_DIR="$ROOT/paper/tables" "$REPO/programs/scripts/run_mems_short.sh" >&2

"$REPO/.venv/bin/python" "$REPO/programs/scripts/paper_tables.py" sim1 \
  "$ROOT/results/rmse_summary.tsv" "$ROOT/paper/tables/sim1_rmse.tex"

echo "=== sim1: figures" >&2
"$MATLAB" -batch "addpath('$REPO/programs/scripts/matlab'); \
plot_mems_heading_ml('$ROOT/results', '$ROOT/paper/figures')" 2>&1 \
  | { grep -v "Directory access\|Vectorized\|unexpected results\|performance\|matlab:warning\|MATLAB:print\|message again" || true; } >&2

if [[ "${KEEP_INPUTS:-0}" != 1 ]]; then
  echo "=== sim1: delete input CSVs" >&2
  find "$DATA_DIR" -maxdepth 1 -name "takeoff_mems_[0-9]*_cpp.csv" -delete
fi
find "$ROOT" -name '._*' -delete   # macOS metadata files on exFAT
echo "Done. Paper files: $ROOT/paper/{tables,figures}. Results: $ROOT/results." >&2
