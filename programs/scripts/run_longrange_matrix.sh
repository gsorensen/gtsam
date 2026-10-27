#!/usr/bin/env bash
# Run the long-range RTK/outage study for one case: {SE3,SE23} x {CB,GM}
# over the Monte Carlo runs of run_longrange_simulation.m, print the RMSE
# tables, write the LaTeX tables and save the 3-sigma plots (run 01) and the
# outage plots (all runs).
#
# Case tag <imu>_<nom|obs> (fog_nom, fog_obs, rlg_nom, rlg_obs). It is in all
# output file names, figure names, table files and table labels.
#
# Data (parnav_ins_simulator/ins_mekf/run_longrange_simulation.m):
#   longrange_<tag>_<run>_100Hz_noisy_biased_aided_at_1Hz_cpp.csv
# 48 min flight, RTK at 1 Hz, GNSS outages of 60/120/300/600 s.
#
# Environment:
#   IMU      fog (default, LCI-100 class) | rlg (HG9900 class) | mems (STIM300 class)
#            | consumer (consumer-grade MEMS)
#   PROFILE  nominal (default) | observable (S-turns and speed changes
#            before each outage; manoeuvre_mode in the generator)
#   AIDING   gnss (default, *_gnss data, GNSS sigma 1.5/3 m) | rtk (original
#            RTK data sets). gnss adds _gnss to the case tag.
#   FRAME    ned (default) | ecef: data of run_longrange_ecef_simulation.m
#            (input tag suffix _ecef), smoothed with --frame ecef
#   LAG      smoother lag [s] (default: the LongRangeFixedLagSmoother default)
#   FULL_COV 1 to log the full 3x3 covariances (--full-cov; default 0)
#   TAG_SUFFIX  added to the case tag in all output names (default none),
#            for example _single (run_longrange_all.sh); in the result CSV
#            names it comes after the bias tag, as in the 14 Oct runs
#   DATA_DIR input CSV dir (default parnav_ins_simulator/data)
#   MC_RUNS  number of Monte Carlo runs (default: the number of noisy/biased
#            data files for the case)
#   OUT      result dir (default programs/scripts/results/longrange_<tag>)
#   FIG_DIR  figure dir (default $OUT/figures); set it to a folder in the
#            Overleaf project to update the paper figures
#   TEX_RELPATH  \includegraphics path prefix in figures_appendix_<tag>.tex
#            (default: the last folder name of FIG_DIR)
#   TABLE_DIR  LaTeX table dir (default $OUT/tables):
#            longrange_<tag>_rmse_all.tex, longrange_<tag>_rmse_outage.tex
#            and longrange_<tag>_pos_end.tex
#   YLIM     plot y-limit mode: half (default) | err | end | max
#   PLOTS    1 (default) | 0 to skip the plots (MATLAB, programs/scripts/matlab)
#   MATLAB   MATLAB binary (default /Applications/MATLAB_R2025b.app/bin/matlab)
#   PREC     significant decimals in the table (default 3)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="${BIN:-$REPO/_build/programs/LongRangeFixedLagSmoother}"
MATLAB="${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}"
IMU="${IMU:-fog}"
case "$IMU" in fog|rlg|mems|consumer) ;; *) echo "Unknown IMU: $IMU (expected fog|rlg|mems|consumer)" >&2; exit 1 ;; esac
PROFILE="${PROFILE:-nominal}"
case "$PROFILE" in nominal) PTAG=nom ;; observable) PTAG=obs ;;
  *) echo "Unknown PROFILE: $PROFILE (expected nominal|observable)" >&2; exit 1 ;; esac
AIDING="${AIDING:-gnss}"
case "$AIDING" in gnss) ASUF="_gnss" ;; rtk) ASUF="" ;;
  *) echo "Unknown AIDING: $AIDING (expected gnss|rtk)" >&2; exit 1 ;; esac
FRAME="${FRAME:-ned}"
case "$FRAME" in ned) FSUF="" ;; ecef) FSUF="_ecef" ;;
  *) echo "Unknown FRAME: $FRAME (expected ned|ecef)" >&2; exit 1 ;; esac
DTAG="${IMU}_${PTAG}${ASUF}${FSUF}"  # data tag (input file names)
TAG="${DTAG}${TAG_SUFFIX:-}"  # case tag (output names)
DATA_DIR="${DATA_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/data}"
if [[ -z "${MC_RUNS:-}" ]]; then
  MC_RUNS=$(find "$DATA_DIR" -maxdepth 1 -name \
    "longrange_${DTAG}_[0-9]*_100Hz_noisy_biased_aided_at_1Hz_cpp.csv" | wc -l | tr -d ' ')
fi
OUT="${OUT:-$REPO/programs/scripts/results/longrange_$TAG}"
FIG_DIR="${FIG_DIR:-$OUT/figures}"
TABLE_DIR="${TABLE_DIR:-$OUT/tables}"
YLIM="${YLIM:-half}"
TEX_RELPATH="${TEX_RELPATH:-$(basename "$FIG_DIR")}"
mkdir -p "$OUT"
source "$REPO/.venv/bin/activate" 2>/dev/null || true

[[ -x "$BIN" ]] || { echo "Build first: cmake --build _build --target LongRangeFixedLagSmoother" >&2; exit 1; }
[[ "$MC_RUNS" -gt 0 ]] || { echo "No data for $DTAG in $DATA_DIR" >&2; exit 1; }

# method-label | preint | bias | extra-flags
combos=(
  "GTSAM-full|legacy|cb|--legacy-increment full"
  "GTSAM-full|legacy|gm|--legacy-increment full"
  "Our-full|se23|cb|--covmethod ours --increment full"
  "Our-full|se23|gm|--covmethod ours --increment full"
)

MANIFEST="$OUT/manifest_$TAG.tsv"; : > "$MANIFEST"
PLOT_MANIFEST="$OUT/manifest_plot_$TAG.tsv"; : > "$PLOT_MANIFEST"
for r in $(seq 1 "$MC_RUNS"); do
  run=$(printf '%02d' "$r")
  f="$DATA_DIR/longrange_${DTAG}_${run}_100Hz_noisy_biased_aided_at_1Hz_cpp.csv"
  [[ -f "$f" ]] || { echo "MISSING dataset: $f" >&2; continue; }
  echo "$TAG run $run/$MC_RUNS" >&2
  # The four combinations of one run go in parallel.
  for c in "${combos[@]}"; do
    IFS='|' read -r label preint bias extra <<< "$c"
    sfx="_${label}_run${run}"
    s23=""; pose="SE3"; [[ "$preint" = se23 ]] && { s23="_se23"; pose="SE23"; }
    log="$OUT/log_${TAG}_${bias}${s23}${sfx}.log"
    # shellcheck disable=SC2086
    "$BIN" --imu "$IMU" --profile "$PROFILE" --data-dir "$DATA_DIR" --run "$r" \
      --preint "$preint" --bias "$bias" $extra \
      --aiding-source "$AIDING" --frame "$FRAME" ${LAG:+--lag "$LAG"} \
      $([[ "${FULL_COV:-0}" = 1 ]] && echo --full-cov) \
      --init-from-truth --output-dir "$OUT/" --output-suffix "${TAG_SUFFIX:-}$sfx" > "$log" 2>&1 \
      || echo "FAIL: run $run $pose $bias $label (see $log)" >&2 &
    csv="$OUT/longrange_${DTAG}_${bias}${s23}${TAG_SUFFIX:-}${sfx}.csv"
    printf '%s\t%s\t%s\t%s\t%s\n' "$run" "$pose" "$bias" "$label" "$csv" >> "$MANIFEST"
    [[ "$r" = 1 ]] && printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
      "LongRange_$PTAG$ASUF$FSUF${TAG_SUFFIX:-}" "$IMU" "$pose" "$bias" "$label" "$csv" >> "$PLOT_MANIFEST"
  done
  wait
done

python "$REPO/programs/scripts/longrange_table.py" "$MANIFEST" \
  --latex-dir "$TABLE_DIR" --tag "$TAG" | tee "$OUT/rmse_longrange_$TAG.tsv"

if [[ "${PLOTS:-1}" = 1 ]]; then
  mkdir -p "$FIG_DIR"
  # MATLAB figures (programs/scripts/matlab): error + 3-sigma of run 01, and
  # the Monte Carlo RMS error and RMS 3-sigma for each outage.
  "$MATLAB" -batch "addpath('$REPO/programs/scripts/matlab'); \
plot_rmse_matrix_ml('$PLOT_MANIFEST', '$FIG_DIR', '$YLIM', '$TEX_RELPATH', 'figures_appendix_$TAG.tex'); \
plot_outage_ml('$MANIFEST', '$TAG', '$FIG_DIR', 30)" 2>&1 \
    | { grep -v "Directory access\|Vectorized\|unexpected results\|performance\|matlab:warning\|MATLAB:print\|message again" || true; } >&2
fi
echo >&2 "Table in $OUT/rmse_longrange_$TAG.tsv, LaTeX tables in $TABLE_DIR ;"
echo >&2 "figures (run 01) in $FIG_DIR."
