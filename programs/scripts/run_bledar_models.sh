#!/usr/bin/env bash
# BLEDAR model test: uncertainty propagation in aiding outages on the real
# multirotor data, for six models (all CB; GNSS aiding, or PARS aiding after
# a GNSS bootstrap with AIDING=pars):
#   gtsam    : stock GTSAM 4.3 CombinedImuFactor (SE(3), tangent), nu_rot c = 1
#   brossard : SE_2(3), Brossard covariance, simple increment, c = 1
#   ours     : SE_2(3), Ours covariance, full increment
#   vanloan  : SE_2(3), Van Loan covariance, full increment
#   liekf    : EkfBledar --filter liekf (full increment), c = 0
#   eskf     : MEKF of ins_mekf (run_eskf_bledar.m, as_is), c = -1
# x IMU rate (2 kHz STIM300 data; 100 Hz by coning/sculling aggregation)
# x one outage per run at each window start in WINDOWS, for each length in
#   LENS; with AIDING=pars or FULL=1 also one run without outage (case "full").
# PARS: the smoother uses its default robust kernel (Geman-McClure); the
# EKFs reject a PARS measurement by the natural test (chi-square, 95 %).
# The smoother logs the run_bledar coast approximation in the outage; the
# EKFs propagate their full covariance. All models use the static initial
# attitude (sigma INIT_SIG) and one fixed in-flight offset (OFFSET), so the
# inputs are the same for all models.
# Output: ROOT/hz<rate>_t<t0>_len<len>/<model>.csv, cut to [t0 - PRE,
# t0 + len + POST] (100 Hz rows), ROOT/hz<rate>_full/<model>.csv from the
# PARS switch time - PRE (AIDING=pars) or from the start (GNSS), and ROOT/logs.
#
# Environment: AIDING (gnss or pars, default gnss), ROOT (default
# /Volumes/T9/TAES/bledar_models; bledar_pars_models for pars), RATES (default
# "2000 100"), WINDOWS (default "815 1050 1110"), LENS (default "30 45 60"),
# FULL (1: add the case "full" with GNSS aiding; WINDOWS="" for this case only),
# PRE/POST (default 60/30), JOBS (default 4), INIT_SIG (default 5,5,10).
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="$REPO/_build/programs/run_bledar"
EKF="$REPO/_build/programs/EkfBledar"
SIM_DIR="${SIM_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/ins_mekf}"
MATLAB="${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}"
AIDING="${AIDING:-gnss}"
if [[ "$AIDING" == pars ]]; then
  ROOT="${ROOT:-/Volumes/T9/TAES/bledar_pars_models}"
else
  ROOT="${ROOT:-/Volumes/T9/TAES/bledar_models}"
fi
RATES="${RATES:-2000 100}"
WINDOWS="${WINDOWS-815 1050 1110}"  # empty: no outage cases
LENS="${LENS:-30 45 60}"
PRE="${PRE:-60}"
POST="${POST:-30}"
JOBS="${JOBS:-4}"
INIT_SIG="${INIT_SIG:-5,5,10}"
# In-flight offset [mg x3, deg/h x3]: pass 1 of Ours at 2 kHz, no outage,
# static initial attitude (run_bledar INFLIGHT_OFFSET line).
OFFSET="${OFFSET:-1.84538087,13.6252348,0.490376381,-0.0434215115,0.0796799493,-0.00735014037}"
COMMON=(--init-attitude static --init-att-sigma "$INIT_SIG" --inflight-offset "$OFFSET"
        --aiding "$AIDING")
SWITCH=400  # run_bledar default PARS switch time [s]
CASES=()
for t0 in $WINDOWS; do for len in $LENS; do CASES+=("$t0:$len"); done; done
[[ "$AIDING" == pars || "${FULL:-0}" == 1 ]] && CASES+=("full")
mkdir -p "$ROOT/logs"

flags_of() {
  case "$1" in
    gtsam)    echo "--preint gtsam --nu-rot 1" ;;
    brossard) echo "--preint se23 --covmethod brossard --increment simple --nu-rot 1" ;;
    ours)     echo "--preint se23 --covmethod ours --increment full" ;;
    vanloan)  echo "--preint se23 --covmethod vanloan --increment full" ;;
  esac
}

cut_window() {  # cut_window <csv> <t0> <len>: keep [t0 - PRE, t0 + len + POST]
  awk -F, -v a="$(($2 - PRE))" -v b="$(($2 + $3 + POST))" \
    'NR == 1 || ($1 >= a && $1 <= b)' "$1" > "$1.tmp" && mv "$1.tmp" "$1"
}

EMAN="$ROOT/eskf_manifest.tsv"; : > "$EMAN"
for hz in $RATES; do
  dec=$((2000 / hz)); stride=$((hz / 100))
  for case in "${CASES[@]}"; do
    if [[ "$case" == full ]]; then
      tag="hz${hz}_full"; t0=$SWITCH; len=2000
      [[ "$AIDING" == pars ]] || t0=$PRE  # GNSS: keep from the start
      args=("${COMMON[@]}" --imu-decimate "$dec" --output-stride "$stride")
    else
      t0="${case%:*}"; len="${case#*:}"; tag="hz${hz}_t${t0}_len${len}"
      args=("${COMMON[@]}" --imu-decimate "$dec" --outage "$t0,$len" --output-stride "$stride")
    fi
    c="$ROOT/$tag"; mkdir -p "$c"
    echo "=== $(date +%H:%M:%S) $tag" >&2
    for m in gtsam brossard ours vanloan; do
      (
        mkdir -p "$c/$m"
        # shellcheck disable=SC2046
        "$BIN" "${args[@]}" $(flags_of $m) --output-dir "$c/$m/" \
          > "$ROOT/logs/${tag}_$m.log" 2>&1 || echo "FAIL: $tag $m" >&2
        mv "$c/$m"/bledar_cb*.csv "$c/$m.csv" && rmdir "$c/$m" && cut_window "$c/$m.csv" "$t0" "$len"
      ) &
      while (( $(jobs -rp | wc -l) >= JOBS )); do sleep 1; done
    done
    "$BIN" "${args[@]}" --preint se23 --export-ekf "$c/ekf_in" \
      > "$ROOT/logs/${tag}_export.log" 2>&1 || echo "FAIL: $tag export" >&2
    (
      "$EKF" --filter liekf --input "$c/ekf_in" --output "$c/liekf.csv" \
        --output-stride "$stride" > "$ROOT/logs/${tag}_liekf.log" 2>&1 \
        || echo "FAIL: $tag liekf" >&2
      cut_window "$c/liekf.csv" "$t0" "$len"
    ) &
    printf '%s\t%s\t%s\t%s\t%s\n' "$c/ekf_in" "$c/eskf.csv" "$stride" "$t0" "$len" >> "$EMAN"
  done
done
wait

echo "=== $(date +%H:%M:%S) ESKF (MATLAB)" >&2
(cd "$SIM_DIR" && "$MATLAB" -batch "run_eskf_bledar('$EMAN', 'as_is', -1, 1)") 2>&1 \
  | { grep -v "Directory access\|arallel pool" || true; } > "$ROOT/logs/eskf.log"
while IFS=$'\t' read -r prefix out _ t0 len; do
  cut_window "$out" "$t0" "$len"
  rm -f "${prefix}_data.csv"
done < "$EMAN"
find "$ROOT" -name '._*' -delete
echo "=== $(date +%H:%M:%S) done: $ROOT" >&2
