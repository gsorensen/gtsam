#!/usr/bin/env bash
# Sim 2 of the paper: long-range fixed-wing flight in ECEF (rotating WGS-84
# Earth, J2 gravity) with a FOG IMU, GNSS at 1 Hz and four outages
# (60/120/300/600 s), one IMU factor across each outage (gravity along the
# path and the gravity gradient). SE_2(3) with the Ours covariance and the
# full increment, for the two bias models (CB and GM).
#   1. generate MC_RUNS input CSVs in DATA_DIR (run_longrange_ecef_simulation.m;
#      about 16 GB for 100 runs),
#   2. run the fixed-lag smoother: result CSVs and manifest in ROOT/results,
#   3. paper_sims.py sim2: summaries in ROOT/results, LaTeX tables
#      (sim2_rmse.tex, sim2_nees.tex) in ROOT/paper/tables,
#   4. figures in ROOT/paper/figures: sim2_nees (plot_paper_nees_ml) and
#      longrange_gm_cb_outages_sim2 (plot_gm_cb_outages_ml),
#   5. delete the input CSVs (KEEP_INPUTS=1 keeps them).
#
# Environment:
#   MC_RUNS   Monte Carlo runs (default 100)
#   ROOT      storage root (default /Volumes/T9/TAES/sim2_v2)
#   DATA_DIR  input CSV dir (default parnav_ins_simulator/data)
#   BIASES    bias models (default "cb gm")
#   ANALYSIS_ONLY  1: skip steps 1, 2 and 5; analyse the existing results
#   MATLAB    MATLAB binary (default /Applications/MATLAB_R2025b.app/bin/matlab)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="${BIN:-$REPO/_build/programs/LongRangeFixedLagSmoother}"
SIM_DIR="${SIM_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/ins_mekf}"
MC_RUNS="${MC_RUNS:-100}"
ROOT="${ROOT:-/Volumes/T9/TAES/sim2_v2}"
DATA_DIR="${DATA_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/data}"
BIASES="${BIASES:-cb gm}"
MATLAB="${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}"
DTAG=fog_nom_gnss_ecef   # input file tag
RES="$ROOT/results"
MANIFEST="$RES/manifest.tsv"
mkdir -p "$DATA_DIR" "$RES" "$ROOT/paper/tables" "$ROOT/paper/figures"

if [[ "${ANALYSIS_ONLY:-0}" != 1 ]]; then
  n=$(find "$DATA_DIR" -maxdepth 1 \
    -name "longrange_${DTAG}_[0-9]*_100Hz_noisy_biased_aided_at_1Hz_cpp.csv" | wc -l | tr -d ' ')
  if [[ "$n" -lt "$MC_RUNS" ]]; then
    need_gb=$(( MC_RUNS * 16 / 100 + 1 ))
    free_gb=$(df -g "$DATA_DIR" | awk 'NR==2 {print $4}')
    (( free_gb > need_gb )) || { echo "need ~${need_gb} GB, only ${free_gb} GB free" >&2; exit 1; }
    echo "=== sim2: generate $MC_RUNS runs" >&2
    mkdir -p "$ROOT/figures_flight"
    (cd "$SIM_DIR" && "$MATLAB" -batch "manoeuvre_mode='nominal'; imu_grades={'fog'}; \
aiding='gnss'; num_mc_runs=$MC_RUNS; data_dir='$DATA_DIR'; \
fig_dir='$ROOT/figures_flight'; save_figures=false; \
run_longrange_ecef_simulation") 2>&1 | { grep -v "^Saved .*_noisy_biased" || true; } >&2
  fi

  echo "=== sim2: run" >&2
  find "$RES" -maxdepth 1 \( -name 'longrange_*.csv' -o -name 'log_*.log' \) -delete
  : > "$MANIFEST"
  for r in $(seq 1 "$MC_RUNS"); do
    run=$(printf '%02d' "$r")
    for bias in $BIASES; do
      sfx="_Our-full_run${run}"
      "$BIN" --imu fog --profile nominal --data-dir "$DATA_DIR" --run "$r" \
        --preint se23 --bias "$bias" --covmethod ours --increment full \
        --aiding-source gnss --frame ecef --full-cov --init-from-truth \
        --output-dir "$RES/" --output-suffix "$sfx" \
        > "$RES/log_${bias}${sfx}.log" 2>&1 \
        || echo "FAIL: run $run $bias" >&2 &
      printf '%s\t%s\t%s\t%s\t%s\n' "$run" SE23 "$bias" Our-full \
        "$RES/longrange_${DTAG}_${bias}_se23${sfx}.csv" >> "$MANIFEST"
    done
    wait
  done
fi

echo "=== sim2: analyse" >&2
"$REPO/.venv/bin/python" "$REPO/programs/scripts/paper_sims.py" sim2 \
  "$MANIFEST" --out-dir "$RES" --table-dir "$ROOT/paper/tables" | tee "$RES/summary.txt"

echo "=== sim2: figures" >&2
"$MATLAB" -batch "addpath('$REPO/programs/scripts/matlab'); \
plot_paper_nees_ml('$RES/nees_time.tsv', '$ROOT/paper/figures/sim2_nees', \
[\"Sim 2\"], [\"Att\" \"Vel\" \"Pos\" \"AccB\" \"GyrB\"], [], [0.2 20]); \
plot_gm_cb_outages_ml('$MANIFEST', 'sim2', '$ROOT/paper/figures')" 2>&1 \
  | { grep -v "Directory access" || true; } >&2

if [[ "${ANALYSIS_ONLY:-0}" != 1 && "${KEEP_INPUTS:-0}" != 1 ]]; then
  echo "=== sim2: delete input CSVs" >&2
  find "$DATA_DIR" -maxdepth 1 -name "longrange_${DTAG}_[0-9]*_cpp.csv" -delete
fi
find "$ROOT" -name '._*' -delete   # macOS metadata files on exFAT
echo "Done. Paper files: $ROOT/paper/{tables,figures}. Results: $RES." >&2
