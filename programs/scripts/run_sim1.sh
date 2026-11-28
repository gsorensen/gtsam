#!/usr/bin/env bash
# Sim 1 of the paper: fixed-wing take-off with a MEMS IMU (STIM300 class) in
# a flat local NED frame, with abrupt manoeuvres (turns of 20-30 deg/s with
# 1 s roll ramps, up to 58 deg of bank, pull-ups and push-overs) and, at
# 600-630 s, a GNSS outage with an abrupt S-turn (one IMU factor across it);
# GNSS at 1 Hz otherwise. Generator: run_takeoff_mems_simulation.m with
# profile 'abrupt_outage'; 2 kHz truth, 100 Hz IMU from the 20 high-rate
# samples of each interval (imu_sub 20, aggregation IMU_AGG), so no increment
# model is exact.
# Filters (CB bias):
#   gtsam    : stock GTSAM 4.3 CombinedImuFactor, SE(3)
#   brossard : SE_2(3), Brossard covariance and simple increment
#   ours     : SE_2(3), Ours covariance and full increment
#   vanloan  : SE_2(3), Van Loan covariance and full increment
#   eskf     : MEKF of ins_mekf (run_eskf_sim1.m), no lag; the initial errors
#              are the draws of the smoother (--print-init)
#   eskf_g   : EkfSim1 --filter eskf (MEKF errors in GTSAM, full increment)
#   liekf    : EkfSim1 --filter liekf (left-invariant EKF, full increment)
# x heading prior (known 2/2/2, unknown 2/2/90 deg) x smoother lag.
#   1. generate MC_RUNS input CSVs in DATA_DIR,
#   2. run the fixed-lag smoother: result CSVs and manifest in ROOT/results,
#   3. analysis of the runs without EXCLUDE_RUNS (manifest and summaries in
#      ROOT/results/no_failed) into ROOT/paper, and of all runs (summaries in
#      ROOT/results/all100) into ROOT/paper_all100. Each paper folder gets:
#      tables (matlab/paper_sims.m: sim1_rmse.tex, sim1_nees.tex and
#      sim1_nees_wide.tex) and figures (the NEES
#      figures of plot_paper_nees_ml and plot_paper_nees_combined_ml, without
#      the lines in FIG_SKIP_LINES, and sim1_profile.pdf of
#      plot_sim1_profile_ml.m),
#   4. delete the input CSVs (KEEP_INPUTS=1 keeps them).
# The defaults give the paper version sim1_v6: ANALYSIS_ONLY=1 remakes its
# paper files from its results. A full run into a ROOT that already has
# results needs OVERWRITE=1.
#
# Environment:
#   MC_RUNS   Monte Carlo runs (default 100)
#   ROOT      storage root (default /Volumes/T9/TAES/sim1_v6, the paper version)
#   DATA_DIR  input CSV dir (default parnav_ins_simulator/data/sim1_inputs)
#   LAGS      smoother lags [s] (default "2 5")
#   INITS     initial attitude sigmas r,p,y [deg] (default "2,2,2 2,2,90")
#   FILTERS   filters to run (default "gtsam brossard ours vanloan eskf
#             liekf", the filters of sim1_v6; eskf_g is also available);
#             only filters with no lag (eskf, eskf_g, liekf): keep the
#             smoother results and add or replace these filters
#   EXCLUDE_RUNS  runs left out of ROOT/paper for all filters (default
#             "77,82": the ESKF diverges; empty: none, and no paper_all100)
#   FIG_SKIP_LINES  filter labels left out of the figures, separated by '|'
#             (default "Van Loan": the same as Ours; it stays in the tables)
#   OVERWRITE 1: allow a full run into a ROOT that already has results
#   ESKF_MECH ESKF mechanisation: as_is (default), exact_q or improved
#   IMU_SUB   truth sub-steps for each IMU sample (default 20)
#   IMU_AGG   aggregation of the high-rate samples: coning_sculling (default;
#             angle and velocity increments with coning and sculling) or mean
#             (mean rate and specific force; the data of sim1_v2 and sim1_v3)
#   NU_ROT    1 (default): each filter adds the velocity rotation
#             compensation nu_rot = c/2 alpha x nu of its mechanisation to
#             the IMU data (which has nu_rot = 0, correct for the full
#             increment): c = 1 for gtsam and brossard (start-of-step R),
#             c = -1 for the eskf (R_k at the end of the step; 0 for the
#             improved mechanisation); 0: no compensation (sim1_v4)
#   PROFILE   generator profile (default abrupt_outage)
#   IMU_HZ    IMU rate [Hz] (default 100); use IMU_SUB = 2000 / IMU_HZ for the
#             2 kHz truth
#   TURN_RAMP optional roll-in/roll-out time of the turns [s]; replaces the
#             value of PROFILE
#   VIB_AVG   1: each IMU sample holds the mean of the vibration over its
#             interval (no aliasing at low IMU rates); 0 (default): the
#             vibration at the sample time (the data of Sim 1)
#   OUTAGES   optional GNSS outages as a MATLAB matrix of [t_start duration]
#             rows, e.g. "[110 100; 600 30]"; replaces the outages of PROFILE
#   ANALYSIS_ONLY  1: skip steps 1, 2 and 5; analyse the existing results
#   MATLAB    MATLAB binary (default /Applications/MATLAB_R2025b.app/bin/matlab)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="${BIN:-$REPO/_build/programs/LongRangeFixedLagSmoother}"
SIM_DIR="${SIM_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/ins_mekf}"
MC_RUNS="${MC_RUNS:-100}"
ROOT="${ROOT:-/Volumes/T9/TAES/sim1_v6}"
DATA_DIR="${DATA_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/data/sim1_inputs}"
LAGS="${LAGS:-2 5}"
INITS="${INITS:-2,2,2 2,2,90}"
FILTERS="${FILTERS:-gtsam brossard ours vanloan eskf liekf}"
EXCLUDE_RUNS="${EXCLUDE_RUNS-77,82}"
FIG_SKIP_LINES="${FIG_SKIP_LINES-Van Loan}"
ESKF_MECH="${ESKF_MECH:-as_is}"
EKF_BIN="${EKF_BIN:-$REPO/_build/programs/EkfSim1}"
FGO_FILTERS=""; NOLAG_FILTERS=""
for filt in $FILTERS; do
  case "$filt" in
    eskf|eskf_g|liekf) NOLAG_FILTERS+="$filt " ;;
    *) FGO_FILTERS+="$filt " ;;
  esac
done
IMU_SUB="${IMU_SUB:-20}"
IMU_AGG="${IMU_AGG:-coning_sculling}"
PROFILE="${PROFILE:-abrupt_outage}"
OUTAGE_SPEC=""
[[ -n "${OUTAGES:-}" ]] && OUTAGE_SPEC="outage_spec=$OUTAGES; "
IMU_HZ="${IMU_HZ:-100}"
[[ -n "${TURN_RAMP:-}" ]] && OUTAGE_SPEC+="turn_ramp_spec=$TURN_RAMP; "
[[ "${VIB_AVG:-0}" = 1 ]] && OUTAGE_SPEC+="vib_avg=true; "
NU_ROT="${NU_ROT:-1}"
ESKF_NU_ROT=0
[[ "$NU_ROT" = 1 && "$ESKF_MECH" != improved ]] && ESKF_NU_ROT=-1
MATLAB="${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}"
TAG=sim1
PREFIX=takeoff_mems
RES="$ROOT/results"
mkdir -p "$DATA_DIR" "$RES" "$ROOT/paper/tables" "$ROOT/paper/figures"

flags_of() {  # smoother flags of a filter
  case "$1" in
    gtsam)    echo "--preint gtsam --nu-rot $NU_ROT" ;;
    brossard) echo "--preint se23 --covmethod brossard --increment simple --nu-rot $NU_ROT" ;;
    ours)     echo "--preint se23 --covmethod ours --increment full" ;;
    vanloan)  echo "--preint se23 --covmethod vanloan --increment full" ;;
    *) echo "Unknown filter: $1" >&2; exit 1 ;;
  esac
}

if [[ "${ANALYSIS_ONLY:-0}" != 1 && -s "$RES/manifest.tsv" && "${OVERWRITE:-0}" != 1 ]]; then
  echo "$RES/manifest.tsv exists: set OVERWRITE=1 to run into $ROOT, or" \
    "ANALYSIS_ONLY=1 to remake the paper files" >&2
  exit 1
fi

if [[ "${ANALYSIS_ONLY:-0}" != 1 ]]; then
  echo "=== sim1: generate $MC_RUNS runs (profile $PROFILE, imu_sub $IMU_SUB, $IMU_AGG)" >&2
  find "$DATA_DIR" -maxdepth 1 -name "${PREFIX}_[0-9]*_cpp.csv" -delete
  (cd "$SIM_DIR" && "$MATLAB" -batch "num_mc_runs=$MC_RUNS; imu_hz=$IMU_HZ; imu_sub=$IMU_SUB; \
profile='$PROFILE'; imu_agg='$IMU_AGG'; data_dir='$DATA_DIR'; ${OUTAGE_SPEC}run_takeoff_mems_simulation") 2>&1 \
    | { grep -v "^Saved \|Warning: Directory" || true; } | tee "$RES/generator.txt" >&2

  MANIFEST="$RES/manifest.tsv"
  if [[ -n "$FGO_FILTERS" ]]; then
  echo "=== sim1: run" >&2
  find "$RES" -mindepth 1 -maxdepth 1 -name 'lag*' -exec rm -rf {} +
  : > "$MANIFEST"
  for lag in $LAGS; do
    for init in $INITS; do
      sub="$RES/lag${lag}_att${init//,/_}"; mkdir -p "$sub"
      echo "lag $lag s, initial attitude sigma $init deg" >&2
      for r in $(seq 1 "$MC_RUNS"); do
        run=$(printf '%02d' "$r")
        f="$DATA_DIR/${PREFIX}_${run}_${IMU_HZ}Hz_noisy_biased_aided_at_1Hz_cpp.csv"
        for filt in $FGO_FILTERS; do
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

  for filt in $NOLAG_FILTERS; do   # replace the rows of these filters
    [[ -f "$MANIFEST" ]] && { grep -v "^$filt"$'\t' "$MANIFEST" > "$MANIFEST.tmp" || true; } \
      && mv "$MANIFEST.tmp" "$MANIFEST"
  done

  if [[ " $FILTERS " = *" eskf "* ]]; then
    echo "=== sim1: ESKF ($ESKF_MECH, nu_rot $ESKF_NU_ROT)" >&2
    EMAN="$RES/eskf_manifest.tsv"; : > "$EMAN"
    TAB=$'\t'
    for init in $INITS; do
      sub="$RES/eskf_att${init//,/_}"; rm -rf "$sub"; mkdir -p "$sub"
      for r in $(seq 1 "$MC_RUNS"); do
        run=$(printf '%02d' "$r")
        f="$DATA_DIR/${PREFIX}_${run}_${IMU_HZ}Hz_noisy_biased_aided_at_1Hz_cpp.csv"
        out="$sub/longrange_${TAG}_cb_eskf_run${run}.csv"
        # Initial errors of the smoother for this run and prior (same seed).
        err=$("$BIN" --imu mems --input "$f" --run "$r" --init-from-truth \
          --init-att-sigma "$init" --tag "$TAG" --bias cb --print-init \
          | awk '/^INIT_ERR/ {$1 = ""; sub(/^ /, ""); gsub(/ /, "\t"); print}')
        [[ -n "$err" ]] || { echo "FAIL: no initial errors, run $run init $init" >&2; exit 1; }
        printf '%s\t%s\t%s\t%s\n' "$f" "$out" "${init//,/$TAB}" "$err" >> "$EMAN"
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' eskf "$init" - cb "$run" "$out" >> "$MANIFEST"
      done
    done
    (cd "$SIM_DIR" && "$MATLAB" -batch "run_eskf_sim1('$EMAN', '$ESKF_MECH', $ESKF_NU_ROT)") 2>&1 \
      | { grep -v "Warning: Directory\|arallel pool\|parpool" || true; } >&2
  fi

  for filt in eskf_g liekf; do
    [[ " $FILTERS " = *" $filt "* ]] || continue
    echo "=== sim1: $filt" >&2
    for init in $INITS; do
      sub="$RES/${filt}_att${init//,/_}"; rm -rf "$sub"; mkdir -p "$sub"
      for r in $(seq 1 "$MC_RUNS"); do
        run=$(printf '%02d' "$r")
        f="$DATA_DIR/${PREFIX}_${run}_${IMU_HZ}Hz_noisy_biased_aided_at_1Hz_cpp.csv"
        out="$sub/longrange_${TAG}_cb_${filt}_run${run}.csv"
        "$EKF_BIN" --filter "${filt%_g}" --input "$f" --output "$out" --run "$r" \
          --init-att-sigma "$init" --gnss-sigma 1.5,3 > "$sub/log_run${run}.log" 2>&1 \
          || echo "FAIL: $filt init $init run $run" >&2 &
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$filt" "$init" - cb "$run" "$out" >> "$MANIFEST"
        (( r % 10 == 0 )) && wait
      done
      wait
    done
  done
fi

GEN_ARGS="imu_hz=$IMU_HZ; imu_sub=$IMU_SUB; profile='$PROFILE'; imu_agg='$IMU_AGG'; ${OUTAGE_SPEC}"
CLEAN="$DATA_DIR/${PREFIX}_01_${IMU_HZ}Hz_aided_at_1Hz_cpp.csv"
PROFILE_PDF=""

figures() {  # $1 nees_time.tsv, $2 figure dir
  local tsv="$1" fig="$2" ftsv="${1%.tsv}_fig.tsv"
  # Leave the FIG_SKIP_LINES filters out of the figures (column 2: line).
  awk -F'\t' -v skip="$FIG_SKIP_LINES" 'BEGIN {n = split(skip, s, "|")}
    {for (i = 1; i <= n; i++) if (s[i] != "" && $2 == s[i]) next; print}' \
    "$tsv" > "$ftsv"
  local lags_m="[${LAGS}]" B='["Att" "Vel" "Pos"]' calls="" lag
  calls+="plot_paper_nees_ml('$ftsv', '$fig/sim1_nees_unknown', $(panels Unknown), $B); "
  calls+="plot_paper_nees_ml('$ftsv', '$fig/sim1_nees_known', $(panels Known), $B); "
  calls+="plot_paper_nees_combined_ml('$ftsv', '$fig/sim1_nees_combined', $lags_m); "
  for lag in $LAGS; do
    calls+="plot_paper_nees_combined_ml('$ftsv', '$fig/sim1_nees_combined_lag$lag', $lag); "
    calls+="plot_paper_nees_ml('$ftsv', '$fig/sim1_nees_lag$lag', [\"Known heading, lag $lag s\" \"Unknown heading, lag $lag s\"], $B, [], [], [660 720], 3, false); "
    calls+="plot_paper_nees_ml('$ftsv', '$fig/sim1_nees_known_lag$lag', \"Known heading, lag $lag s\", $B, [], [], [660 720], 3, false, false); "
    calls+="plot_paper_nees_ml('$ftsv', '$fig/sim1_nees_unknown_lag$lag', \"Unknown heading, lag $lag s\", $B, [], [], [660 720], 3, false, false); "
  done
  "$MATLAB" -batch "set(0, 'DefaultFigureVisible', 'off'); \
addpath('$REPO/programs/scripts/matlab'); $calls" 2>&1 \
    | { grep -v "Directory access" || true; } >&2
  # Flight profile (one clean run); made once, then copied.
  if [[ -z "$PROFILE_PDF" ]]; then
    local clean="$CLEAN" tmp=""
    if [[ ! -s "$clean" ]]; then
      tmp="$(mktemp -d)"
      (cd "$SIM_DIR" && "$MATLAB" -batch "num_mc_runs=1; ${GEN_ARGS}data_dir='$tmp'; \
run_takeoff_mems_simulation") > /dev/null 2>&1
      clean="$tmp/$(basename "$CLEAN")"
    fi
    "$MATLAB" -batch "set(0, 'DefaultFigureVisible', 'off'); \
addpath('$REPO/programs/scripts/matlab'); plot_sim1_profile_ml('$clean', '$fig/sim1_profile')" 2>&1 \
      | { grep -v "Directory access" || true; } >&2
    [[ -n "$tmp" ]] && rm -rf "$tmp"
    PROFILE_PDF="$fig/sim1_profile.pdf"
  else
    cp -X "$PROFILE_PDF" "${PROFILE_PDF%.pdf}.png" "$fig/"
  fi
}

analyse() {  # $1 manifest, $2 summary dir, $3 paper dir
  mkdir -p "$2" "$3/tables" "$3/figures"
  "$MATLAB" -batch "addpath('$REPO/programs/scripts/matlab'); \
paper_sims('sim1', '$1', '$2', '$3/tables'); \
paper_sims('sim1_wide', '$2/nees_time.tsv', '', '$3/tables')" 2>&1 \
    | { grep -v "Directory access" || true; } | tee "$2/summary.txt"
  echo "=== sim1: figures in $3/figures" >&2
  figures "$2/nees_time.tsv" "$3/figures"
}

panels() {  # MATLAB string array of the panels of one heading prior
  local s=""
  for lag in $LAGS; do s+="\"$1 heading, lag $lag s\" "; done
  echo "[$s]"
}

if [[ -n "$EXCLUDE_RUNS" ]]; then
  echo "=== sim1: analyse, runs $EXCLUDE_RUNS left out -> $ROOT/paper" >&2
  mkdir -p "$RES/no_failed"
  awk -F'\t' -v ex="$EXCLUDE_RUNS" 'BEGIN {n = split(ex, e, ","); for (i = 1; i <= n; i++) x[e[i] + 0] = 1}
    !(($5 + 0) in x)' "$RES/manifest.tsv" > "$RES/no_failed/manifest.tsv"
  analyse "$RES/no_failed/manifest.tsv" "$RES/no_failed" "$ROOT/paper"
  echo "=== sim1: analyse, all runs -> $ROOT/paper_all100" >&2
  analyse "$RES/manifest.tsv" "$RES/all100" "$ROOT/paper_all100"
else
  echo "=== sim1: analyse, all runs -> $ROOT/paper" >&2
  analyse "$RES/manifest.tsv" "$RES/all100" "$ROOT/paper"
fi

if [[ "${ANALYSIS_ONLY:-0}" != 1 && "${KEEP_INPUTS:-0}" != 1 ]]; then
  echo "=== sim1: delete input CSVs" >&2
  find "$DATA_DIR" -maxdepth 1 -name "${PREFIX}_[0-9]*_cpp.csv" -delete
fi
find "$ROOT" -name '._*' -delete   # macOS metadata files on exFAT
echo "Done. Paper files: $ROOT/paper/{tables,figures} (sync_sims_to_overleaf.sh). Results: $RES." >&2
