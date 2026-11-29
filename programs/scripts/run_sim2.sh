#!/usr/bin/env bash
# Sim 2 of the paper: long-range fixed-wing flight in ECEF (rotating WGS-84
# Earth, J2 gravity) with a FOG IMU, GNSS at 1 Hz and four outages
# (60/120/300/600 s), one IMU factor across each outage.
#   1. Generate the input runs (run_longrange_ecef_simulation.m; about 16 GB
#      for 100 runs).
#   2. Run the filters on each run, for the CB and GM bias models. Result
#      CSVs and manifest.tsv go to ROOT/results.
#        Our-full:        SE_2(3), Ours covariance and full increment
#        Brossard-simple: SE_2(3), Brossard covariance and simple increment
#        ESKF:            MATLAB MEKF with an ECEF strapdown (run_eskf_sim2.m)
#   3. Make the paper tables and figures (make_paper_outputs.m).
#   4. Delete the input CSVs.
# To remake only the paper files from the results:
#   matlab -batch "addpath('programs/scripts/matlab'); make_paper_outputs('sim2')"
#
# Settings (environment):
#   MC_RUNS  Monte Carlo runs (default 100)
#   ROOT     result folder (default /Volumes/T9/TAES/sim2_v3, the paper version)
#   OVERWRITE=1  allow a run into a ROOT that already has results
set -euo pipefail

MC_RUNS="${MC_RUNS:-100}"
ROOT="${ROOT:-/Volumes/T9/TAES/sim2_v3}"

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SMOOTHER="$REPO/_build/programs/LongRangeFixedLagSmoother"
SIM_DIR=/Users/ghms/ws/ntnu/parnav_ins_simulator/ins_mekf
DATA_DIR=/Users/ghms/ws/ntnu/parnav_ins_simulator/data
MATLAB=/Applications/MATLAB_R2025b.app/bin/matlab
DTAG=fog_nom_gnss_ecef   # input file tag
RES="$ROOT/results"
MANIFEST="$RES/manifest.tsv"

matlab_in() {  # run the MATLAB code $2 in the folder $1
  (cd "$1" && "$MATLAB" -batch "addpath('$REPO/programs/scripts/matlab'); $2") 2>&1 \
    | { grep -v "Directory access\|arallel pool\|parpool\|^Saved " || true; }
}
input_of() { printf '%s/longrange_%s_%02d_100Hz_noisy_biased_aided_at_1Hz_cpp.csv' "$DATA_DIR" "$DTAG" "$1"; }

if [[ -s "$MANIFEST" && "${OVERWRITE:-0}" != 1 ]]; then
  echo "$MANIFEST exists: set OVERWRITE=1 to run into $ROOT," >&2
  echo "or remake only the paper files with make_paper_outputs('sim2')." >&2
  exit 1
fi
need_gb=$(( MC_RUNS * 16 / 100 + 1 ))
free_gb=$(df -g "$DATA_DIR" | awk 'NR == 2 {print $4}')
if (( free_gb <= need_gb )); then
  echo "The inputs need about $need_gb GB; only $free_gb GB free on $DATA_DIR." >&2
  exit 1
fi
mkdir -p "$RES"

echo "=== 1. Generate $MC_RUNS runs" >&2
matlab_in "$SIM_DIR" "num_mc_runs = $MC_RUNS; manoeuvre_mode = 'nominal'; \
imu_grades = {'fog'}; aiding = 'gnss'; data_dir = '$DATA_DIR'; \
run_longrange_ecef_simulation" >&2

echo "=== 2. Run the filters" >&2
find "$RES" -maxdepth 1 \( -name 'longrange_*.csv' -o -name 'log_*.log' \) -delete
: > "$MANIFEST"
jobs_file="$RES/eskf_manifest.tsv"; : > "$jobs_file"
for r in $(seq 1 "$MC_RUNS"); do
  for bias in cb gm; do
    for method in Our-full Brossard-simple; do
      case "$method" in
        Our-full)        flags="--covmethod ours --increment full" ;;
        Brossard-simple) flags="--covmethod brossard --increment simple" ;;
      esac
      sfx=$(printf '_%s_run%02d' "$method" "$r")
      # shellcheck disable=SC2086
      "$SMOOTHER" --imu fog --profile nominal --data-dir "$DATA_DIR" --run "$r" \
        --preint se23 --bias "$bias" $flags --aiding-source gnss --frame ecef \
        --full-cov --init-from-truth --output-dir "$RES/" --output-suffix "$sfx" \
        > "$RES/log_${bias}${sfx}.log" 2>&1 || echo "FAIL: run $r $bias $method" >&2 &
      printf '%02d\tSE23\t%s\t%s\t%s\n' "$r" "$bias" "$method" \
        "$RES/longrange_${DTAG}_${bias}_se23${sfx}.csv" >> "$MANIFEST"
    done
    csv=$(printf '%s/longrange_%s_%s_eskf_ESKF_run%02d.csv' "$RES" "$DTAG" "$bias" "$r")
    printf '%s\t%s\t%s\n' "$(input_of "$r")" "$csv" "$bias" >> "$jobs_file"
    printf '%02d\tSE23\t%s\tESKF\t%s\n' "$r" "$bias" "$csv" >> "$MANIFEST"
  done
  wait
done
echo "ESKF" >&2
matlab_in "$SIM_DIR" "run_eskf_sim2('$jobs_file')" >&2

echo "=== 3. Paper tables and figures" >&2
matlab_in "$REPO" "make_paper_outputs('sim2', '$ROOT')" | tee "$RES/summary.txt" >&2

echo "=== 4. Delete the input CSVs" >&2
find "$DATA_DIR" -maxdepth 1 -name "longrange_${DTAG}_*_cpp.csv" -delete
find "$ROOT" -name '._*' -delete   # macOS metadata files on exFAT
echo "Done. Copy the paper files with sync_sims_to_overleaf.sh." >&2
