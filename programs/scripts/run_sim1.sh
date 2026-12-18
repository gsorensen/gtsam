#!/usr/bin/env bash
# Sim 1 of the paper: fixed-wing take-off with a MEMS IMU (STIM300 class) in
# a flat NED frame, abrupt manoeuvres and a 30 s GNSS outage with an abrupt
# S-turn (one IMU factor across it); GNSS at 1 Hz otherwise.
#   1. Generate the input runs (run_takeoff_mems_simulation.m: profile
#      abrupt_outage, 2 kHz truth, 100 Hz IMU with coning and sculling).
#   2. Run the filters on each run (CB bias). Result CSVs and manifest.tsv
#      go to ROOT/results.
#        gtsam, brossard, ours, vanloan: fixed-lag smoother (LAGS)
#        eskf: MATLAB MEKF (run_eskf_sim1.m), liekf: EkfSim1 (no lag)
#   3. Make the paper tables and figures (make_paper_outputs.m).
#   4. Delete the input CSVs.
# To remake only the paper files from the results:
#   matlab -batch "addpath('programs/scripts/matlab'); make_paper_outputs('sim1')"
#
# Settings (environment):
#   MC_RUNS  Monte Carlo runs (default 100)
#   ROOT     result folder (default /Volumes/T9/TAES/sim1_v7, the paper version)
#   LAGS     smoother lags [s] (default "2 5")
#   INITS    initial attitude sigmas r,p,y [deg] (default "2,2,2 2,2,90")
#   FILTERS  filters to run (default "gtsam brossard ours vanloan eskf liekf");
#            the manifest rows of the other filters are kept
#   OVERWRITE=1  allow a run into a ROOT that already has results
set -euo pipefail

MC_RUNS="${MC_RUNS:-100}"
ROOT="${ROOT:-/Volumes/T9/TAES/sim1_v7}"
LAGS="${LAGS:-2 5}"
INITS="${INITS:-2,2,2 2,2,90}"
FILTERS="${FILTERS:-gtsam brossard ours vanloan eskf liekf}"

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SMOOTHER="$REPO/_build/programs/LongRangeFixedLagSmoother"
EKF="$REPO/_build/programs/EkfSim1"
SIM_DIR=/Users/ghms/ws/ntnu/parnav_ins_simulator/ins_mekf
DATA_DIR=/Users/ghms/ws/ntnu/parnav_ins_simulator/data/sim1_inputs
MATLAB=/Applications/MATLAB_R2025b.app/bin/matlab
RES="$ROOT/results"
MANIFEST="$RES/manifest.tsv"

matlab_in() {  # run the MATLAB code $2 in the folder $1
  (cd "$1" && "$MATLAB" -batch "addpath('$REPO/programs/scripts/matlab'); $2") 2>&1 \
    | { grep -v "Directory access\|arallel pool\|parpool\|^Saved " || true; }
}
input_of() { printf '%s/takeoff_mems_%02d_100Hz_noisy_biased_aided_at_1Hz_cpp.csv' "$DATA_DIR" "$1"; }
add_row() { printf '%s\t%s\t%s\tcb\t%02d\t%s\n' "$@" >> "$MANIFEST"; }  # filter init lag run csv

if [[ -s "$MANIFEST" && "${OVERWRITE:-0}" != 1 ]]; then
  echo "$MANIFEST exists: set OVERWRITE=1 to run into $ROOT," >&2
  echo "or remake only the paper files with make_paper_outputs('sim1')." >&2
  exit 1
fi
mkdir -p "$DATA_DIR" "$RES"

echo "=== 1. Generate $MC_RUNS runs" >&2
find "$DATA_DIR" -maxdepth 1 -name 'takeoff_mems_*_cpp.csv' -delete
matlab_in "$SIM_DIR" "num_mc_runs = $MC_RUNS; imu_hz = 100; imu_sub = 20; \
profile = 'abrupt_outage'; imu_agg = 'coning_sculling'; data_dir = '$DATA_DIR'; \
run_takeoff_mems_simulation" | tee "$RES/generator.txt" >&2

# Keep the manifest rows of the filters that are not run now.
touch "$MANIFEST"
for f in $FILTERS; do
  { grep -v "^$f"$'\t' "$MANIFEST" || true; } > "$MANIFEST.tmp"
  mv "$MANIFEST.tmp" "$MANIFEST"
done

echo "=== 2. Run the filters: $FILTERS" >&2
for filt in $FILTERS; do
  case "$filt" in
    gtsam)    flags="--preint gtsam --nu-rot 1" ;;
    brossard) flags="--preint se23 --covmethod brossard --increment simple --nu-rot 1" ;;
    ours)     flags="--preint se23 --covmethod ours --increment full" ;;
    vanloan)  flags="--preint se23 --covmethod vanloan --increment full" ;;
    eskf|liekf) continue ;;
    *) echo "Unknown filter: $filt" >&2; exit 1 ;;
  esac
  [[ "$filt" = gtsam ]] && tag=gtsam || tag=se23
  echo "smoother: $filt" >&2
  for lag in $LAGS; do
    for init in $INITS; do
      out="$RES/lag${lag}_att${init//,/_}"; mkdir -p "$out"
      for r in $(seq 1 "$MC_RUNS"); do
        sfx=$(printf '_%s_run%02d' "$filt" "$r")
        # shellcheck disable=SC2086
        "$SMOOTHER" --imu mems --input "$(input_of "$r")" --run "$r" --init-from-truth \
          --gnss-sigma 1.5,3 --init-att-sigma "$init" --lag "$lag" --full-cov \
          --tag sim1 --bias cb $flags --output-dir "$out/" --output-suffix "$sfx" \
          > "$out/log$sfx.log" 2>&1 || echo "FAIL: $filt lag $lag init $init run $r" >&2 &
        add_row "$filt" "$init" "$lag" "$r" "$out/longrange_sim1_cb_${tag}${sfx}.csv"
        if (( r % 10 == 0 )); then wait; fi
      done
      wait
    done
  done
done

if [[ " $FILTERS " = *" eskf "* ]]; then
  echo "ESKF (initial errors of the smoother draws)" >&2
  jobs_file="$RES/eskf_manifest.tsv"; : > "$jobs_file"
  for init in $INITS; do
    out="$RES/eskf_att${init//,/_}"; rm -rf "$out"; mkdir -p "$out"
    for r in $(seq 1 "$MC_RUNS"); do
      csv=$(printf '%s/longrange_sim1_cb_eskf_run%02d.csv' "$out" "$r")
      err=$("$SMOOTHER" --imu mems --input "$(input_of "$r")" --run "$r" --init-from-truth \
        --init-att-sigma "$init" --tag sim1 --bias cb --print-init \
        | awk '/^INIT_ERR/ {$1 = ""; sub(/^ /, ""); gsub(/ /, "\t"); print}')
      printf '%s\t%s\t%s\t%s\n' "$(input_of "$r")" "$csv" "${init//,/$'\t'}" "$err" >> "$jobs_file"
      add_row eskf "$init" - "$r" "$csv"
    done
  done
  matlab_in "$SIM_DIR" "run_eskf_sim1('$jobs_file', 'as_is', -1)" >&2
fi

if [[ " $FILTERS " = *" liekf "* ]]; then
  echo "LIEKF" >&2
  for init in $INITS; do
    out="$RES/liekf_att${init//,/_}"; rm -rf "$out"; mkdir -p "$out"
    for r in $(seq 1 "$MC_RUNS"); do
      csv=$(printf '%s/longrange_sim1_cb_liekf_run%02d.csv' "$out" "$r")
      "$EKF" --filter liekf --input "$(input_of "$r")" --output "$csv" --run "$r" \
        --init-att-sigma "$init" --gnss-sigma 1.5,3 > "${csv%.csv}.log" 2>&1 \
        || echo "FAIL: liekf init $init run $r" >&2 &
      add_row liekf "$init" - "$r" "$csv"
      if (( r % 10 == 0 )); then wait; fi
    done
    wait
  done
fi

echo "=== 3. Paper tables and figures" >&2
matlab_in "$REPO" "make_paper_outputs('sim1', '$ROOT')" | tee "$RES/summary.txt" >&2

echo "=== 4. Delete the input CSVs" >&2
find "$DATA_DIR" -maxdepth 1 -name 'takeoff_mems_*_cpp.csv' -delete
find "$ROOT" -name '._*' -delete   # macOS metadata files on exFAT
echo "Done. Copy the paper files with sync_sims_to_overleaf.sh." >&2
