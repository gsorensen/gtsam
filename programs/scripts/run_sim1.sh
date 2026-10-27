#!/usr/bin/env bash
# Sim 1 of the paper: fixed-wing take-off with a MEMS IMU (STIM300 class) in
# a flat local NED frame, with abrupt manoeuvres (turns of 20-30 deg/s with
# 1 s roll ramps, up to 58 deg of bank, pull-ups and push-overs) and, at
# 600-630 s, a GNSS outage with an abrupt S-turn (one IMU factor across it);
# GNSS at 1 Hz otherwise. Generator: run_takeoff_mems_simulation.m with
# profile 'abrupt_outage'; 2 kHz truth, IMU = mean rate and specific force
# over each 100 Hz interval (imu_sub 20), so no increment model is exact.
# Filters (CB bias):
#   gtsam    : stock GTSAM 4.3 CombinedImuFactor, SE(3)
#   brossard : SE_2(3), Brossard covariance and simple increment
#   ours     : SE_2(3), Ours covariance and full increment
#   vanloan  : SE_2(3), Van Loan covariance and full increment
# x heading prior (known 2/2/2, unknown 2/2/90 deg) x smoother lag.
#   1. generate MC_RUNS input CSVs in DATA_DIR,
#   2. run the fixed-lag smoother: result CSVs and manifest in ROOT/results,
#   3. paper_sims.py sim1: summaries in ROOT/results, LaTeX tables
#      (sim1_rmse.tex, sim1_nees.tex) in ROOT/paper/tables,
#   4. figures (plot_paper_nees_ml): sim1_nees_unknown, sim1_nees_known in
#      ROOT/paper/figures,
#   5. delete the input CSVs (KEEP_INPUTS=1 keeps them).
#
# Environment:
#   MC_RUNS   Monte Carlo runs (default 100)
#   ROOT      storage root (default /Volumes/T9/TAES/sim1_v2)
#   DATA_DIR  input CSV dir (default parnav_ins_simulator/data/sim1_inputs)
#   LAGS      smoother lags [s] (default "2 5")
#   INITS     initial attitude sigmas r,p,y [deg] (default "2,2,2 2,2,90")
#   FILTERS   filters to run (default "gtsam brossard ours vanloan")
#   IMU_SUB   truth sub-steps for each IMU sample (default 20)
#   PROFILE   generator profile (default abrupt_outage)
#   ANALYSIS_ONLY  1: skip steps 1, 2 and 5; analyse the existing results
#   MATLAB    MATLAB binary (default /Applications/MATLAB_R2025b.app/bin/matlab)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="${BIN:-$REPO/_build/programs/LongRangeFixedLagSmoother}"
SIM_DIR="${SIM_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/ins_mekf}"
MC_RUNS="${MC_RUNS:-100}"
ROOT="${ROOT:-/Volumes/T9/TAES/sim1_v2}"
DATA_DIR="${DATA_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/data/sim1_inputs}"
LAGS="${LAGS:-2 5}"
INITS="${INITS:-2,2,2 2,2,90}"
FILTERS="${FILTERS:-gtsam brossard ours vanloan}"
IMU_SUB="${IMU_SUB:-20}"
PROFILE="${PROFILE:-abrupt_outage}"
MATLAB="${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}"
TAG=sim1
PREFIX=takeoff_mems
RES="$ROOT/results"
mkdir -p "$DATA_DIR" "$RES" "$ROOT/paper/tables" "$ROOT/paper/figures"

flags_of() {  # smoother flags of a filter
  case "$1" in
    gtsam)    echo "--preint gtsam" ;;
    brossard) echo "--preint se23 --covmethod brossard --increment simple" ;;
    ours)     echo "--preint se23 --covmethod ours --increment full" ;;
    vanloan)  echo "--preint se23 --covmethod vanloan --increment full" ;;
    *) echo "Unknown filter: $1" >&2; exit 1 ;;
  esac
}

if [[ "${ANALYSIS_ONLY:-0}" != 1 ]]; then
  echo "=== sim1: generate $MC_RUNS runs (profile $PROFILE, imu_sub $IMU_SUB)" >&2
  find "$DATA_DIR" -maxdepth 1 -name "${PREFIX}_[0-9]*_cpp.csv" -delete
  (cd "$SIM_DIR" && "$MATLAB" -batch "num_mc_runs=$MC_RUNS; imu_sub=$IMU_SUB; \
profile='$PROFILE'; data_dir='$DATA_DIR'; run_takeoff_mems_simulation") 2>&1 \
    | { grep -v "^Saved \|Warning: Directory" || true; } | tee "$RES/generator.txt" >&2

  echo "=== sim1: run" >&2
  find "$RES" -mindepth 1 -maxdepth 1 -name 'lag*' -exec rm -rf {} +
  MANIFEST="$RES/manifest.tsv"; : > "$MANIFEST"
  for lag in $LAGS; do
    for init in $INITS; do
      sub="$RES/lag${lag}_att${init//,/_}"; mkdir -p "$sub"
      echo "lag $lag s, initial attitude sigma $init deg" >&2
      for r in $(seq 1 "$MC_RUNS"); do
        run=$(printf '%02d' "$r")
        f="$DATA_DIR/${PREFIX}_${run}_100Hz_noisy_biased_aided_at_1Hz_cpp.csv"
        for filt in $FILTERS; do
          sfx="_${filt}_run${run}"
          # shellcheck disable=SC2046
          "$BIN" --imu mems --input "$f" --run "$r" --init-from-truth \
            --gnss-sigma 1.5,3 --init-att-sigma "$init" --lag "$lag" \
            --full-cov --tag "$TAG" --bias cb $(flags_of "$filt") \
            --output-dir "$sub/" --output-suffix "$sfx" \
            > "$sub/log${sfx}.log" 2>&1 \
            || echo "FAIL: lag $lag init $init run $run $filt" >&2 &
          case "$filt" in gtsam) ptag=_gtsam ;; *) ptag=_se23 ;; esac
          printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$filt" "$init" "$lag" cb "$run" \
            "$sub/longrange_${TAG}_cb${ptag}${sfx}.csv" >> "$MANIFEST"
        done
        wait
      done
    done
  done
fi

echo "=== sim1: analyse" >&2
"$REPO/.venv/bin/python" "$REPO/programs/scripts/paper_sims.py" sim1 \
  "$RES/manifest.tsv" --out-dir "$RES" --table-dir "$ROOT/paper/tables" \
  | tee "$RES/summary.txt"

echo "=== sim1: figures" >&2
panels() {  # MATLAB string array of the panels of one heading prior
  local s=""
  for lag in $LAGS; do s+="\"$1 heading, lag $lag s\" "; done
  echo "[$s]"
}
"$MATLAB" -batch "addpath('$REPO/programs/scripts/matlab'); \
plot_paper_nees_ml('$RES/nees_time.tsv', '$ROOT/paper/figures/sim1_nees_unknown', \
$(panels Unknown), [\"Att\" \"Vel\" \"Pos\"]); \
plot_paper_nees_ml('$RES/nees_time.tsv', '$ROOT/paper/figures/sim1_nees_known', \
$(panels Known), [\"Att\" \"Vel\" \"Pos\"])" 2>&1 \
  | { grep -v "Directory access" || true; } >&2

if [[ "${ANALYSIS_ONLY:-0}" != 1 && "${KEEP_INPUTS:-0}" != 1 ]]; then
  echo "=== sim1: delete input CSVs" >&2
  find "$DATA_DIR" -maxdepth 1 -name "${PREFIX}_[0-9]*_cpp.csv" -delete
fi
find "$ROOT" -name '._*' -delete   # macOS metadata files on exFAT
echo "Done. Paper files: $ROOT/paper/{tables,figures}. Results: $RES." >&2
