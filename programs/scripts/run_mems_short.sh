#!/usr/bin/env bash
# Covariance study on the short MEMS flight (run_mems_short_simulation.m):
# {SE3,SE23} x {CB,GM} x smoother lags x initial attitude sigmas, over the
# Monte Carlo runs. The initial errors are drawn from the prior in the
# smoother (--init-att-sigma). Writes a manifest (lag, init, pose, bias, run,
# csv) and runs mems_covariance_analysis.py on it.
#
# Environment:
#   DATA_DIR  input CSVs (mems_short_<run>_100Hz_noisy_biased_aided_at_1Hz_cpp.csv)
#   OUT       result dir (default programs/scripts/results/mems_short)
#   RUNS      Monte Carlo runs (default: number of noisy/biased files)
#   LAGS      smoother lags [s] (default "2 5 10")
#   INITS     initial attitude sigmas r,p,y [deg] (default "2,2,90 2,2,2";
#             the second is the reference with a known heading)
#   DATA_PREFIX  input file prefix (default mems_short; takeoff_mems for
#             run_takeoff_mems_simulation.m)
#   TAG       output name tag (default mems_short)
#   WINDOWS   analysis time windows a-b,c-d,... [s] (default: 30 min flight)
#   PHASES    RMSE phases name:a-b,... [s] (default: full flight only)
#   TABLE_DIR LaTeX RMSE tables (default: none)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="${BIN:-$REPO/_build/programs/LongRangeFixedLagSmoother}"
DATA_DIR="${DATA_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/data}"
OUT="${OUT:-$REPO/programs/scripts/results/mems_short}"
LAGS="${LAGS:-2 5 10}"
INITS="${INITS:-2,2,90 2,2,2}"
DATA_PREFIX="${DATA_PREFIX:-mems_short}"
TAG="${TAG:-mems_short}"
if [[ -z "${RUNS:-}" ]]; then
  RUNS=$(find "$DATA_DIR" -maxdepth 1 -name \
    "${DATA_PREFIX}_[0-9]*_100Hz_noisy_biased_aided_at_1Hz_cpp.csv" | wc -l | tr -d ' ')
fi
[[ "$RUNS" -gt 0 ]] || { echo "No $DATA_PREFIX data in $DATA_DIR" >&2; exit 1; }
mkdir -p "$OUT"
source "$REPO/.venv/bin/activate" 2>/dev/null || true

# pose | preint flags
filters=(
  "SE3|--preint legacy --legacy-increment full"
  "SE23|--preint se23 --covmethod ours --increment full"
)
MANIFEST="$OUT/manifest.tsv"; : > "$MANIFEST"
for lag in $LAGS; do
  for init in $INITS; do
    sub="$OUT/lag${lag}_att${init//,/_}"; mkdir -p "$sub"
    echo "lag $lag s, initial attitude sigma $init deg" >&2
    for r in $(seq 1 "$RUNS"); do
      run=$(printf '%02d' "$r")
      f="$DATA_DIR/${DATA_PREFIX}_${run}_100Hz_noisy_biased_aided_at_1Hz_cpp.csv"
      for fl in "${filters[@]}"; do
        IFS='|' read -r pose pflags <<< "$fl"
        for bias in cb gm; do
          sfx="_run${run}"
          # shellcheck disable=SC2086
          "$BIN" --imu mems --input "$f" --run "$r" --init-from-truth \
            --gnss-sigma 1.5,3 --init-att-sigma "$init" --lag "$lag" \
            --full-cov --tag "$TAG" --bias "$bias" $pflags \
            --output-dir "$sub/" --output-suffix "$sfx" \
            > "$sub/log_${pose}_${bias}${sfx}.log" 2>&1 \
            || echo "FAIL: lag $lag init $init run $run $pose $bias" >&2 &
          s23=""; [[ "$pose" = SE23 ]] && s23="_se23"
          printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$lag" "$init" "$pose" "$bias" "$run" \
            "$sub/longrange_${TAG}_${bias}${s23}${sfx}.csv" >> "$MANIFEST"
        done
      done
      wait
    done
  done
done

python "$REPO/programs/scripts/mems_covariance_analysis.py" "$MANIFEST" \
  --out-dir "$OUT" --tag "$TAG" ${WINDOWS:+--windows "$WINDOWS"} \
  ${PHASES:+--phases "$PHASES"} \
  ${TABLE_DIR:+--latex-dir "$TABLE_DIR"} | tee "$OUT/covariance_summary.txt"
