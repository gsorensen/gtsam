#!/usr/bin/env bash
# BLEDAR outage study: 10 s outages of the aiding (GNSS case and PARS case),
# four filters (SE(3)/SE_2(3) x CB/GM), to compare how the uncertainty
# propagates without aiding.
#
# For each case: run_bledar with all --outage windows (one run per filter, in
# parallel), then cut each window [t0 - PRE, t0 + LEN + POST] into
#   $OUT/<case>_<phase>/bledar_{cb,gm}[_se23].csv
# and delete the full result CSVs (~700 MB each). Then:
#   - figures: $OUT/figures/bledar_<case>_<phase>_error_3sigma.{pdf,png}
#     (plot_bledar_ml, error against DUNE; REFERENCE=rtk: plot_3sigma_ml)
#   - summary: $OUT/outage_summary.tsv (bledar_outage_summary.py): 3-sigma at
#     the start and the end of each outage, and the position error against
#     RTK at the end.
# The 3-sigma in an outage is the run_bledar approximation: last keyframe
# covariance + preintegrated noise covariance.
#
# Environment:
#   CASES      aiding cases (default "gnss pars"); pars hands over at 400 s
#   OUTAGES    phase:t0 list (default "descent:815 hover:1050 manoeuvre:1110")
#   LEN        outage length [s] (default 10)
#   PRE, POST  window margins before and after the outage [s] (default 5, 10)
#   OUT        result folder (default programs/scripts/results/bledar_outage)
#   REFERENCE  dune (default) | rtk: error reference of the figures
#   ANALYSIS_ONLY=1  skip the runs; use the window CSVs in $OUT
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="${BIN:-$REPO/_build/programs/run_bledar}"
CASES="${CASES:-gnss pars}"
OUTAGES="${OUTAGES:-descent:815 hover:1050 manoeuvre:1110}"
LEN="${LEN:-10}"
PRE="${PRE:-5}"
POST="${POST:-10}"
OUT="${OUT:-$REPO/programs/scripts/results/bledar_outage}"
REFERENCE="${REFERENCE:-dune}"
ANALYSIS_ONLY="${ANALYSIS_ONLY:-0}"
MATLAB="${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}"
PY="${PY:-$REPO/.venv/bin/python}"
case "$REFERENCE" in dune|rtk) ;; *)
  echo "Invalid REFERENCE: $REFERENCE (expected dune|rtk)" >&2; exit 1 ;; esac

OUTAGE_ARGS=()
for o in $OUTAGES; do OUTAGE_ARGS+=(--outage "${o#*:},$LEN"); done
mkdir -p "$OUT/logs" "$OUT/figures"

if [[ "$ANALYSIS_ONLY" != 1 ]]; then
  for c in $CASES; do
    tmp="$OUT/full_$c"; mkdir -p "$tmp"
    for pb in "se3 cb" "se3 gm" "se23 cb" "se23 gm"; do
      read -r preint bias <<< "$pb"
      tag="$bias"; [[ "$preint" = se23 ]] && tag="${bias}_se23"
      "$BIN" --aiding "$c" --preint "$preint" --bias "$bias" "${OUTAGE_ARGS[@]}" \
        --output-dir "$tmp/" > "$OUT/logs/bledar_${c}_${tag}.log" 2>&1 &
    done
    wait
    echo "=== $c: cut the outage windows"
    "$PY" - "$tmp" "$OUT" "$c" "$LEN" "$PRE" "$POST" $OUTAGES <<'EOF'
import os, sys
import pandas as pd
tmp, out, case = sys.argv[1:4]
length, pre, post = map(float, sys.argv[4:7])
for tag in ["cb", "gm", "cb_se23", "gm_se23"]:
    df = pd.read_csv(f"{tmp}/bledar_{tag}.csv")
    for o in sys.argv[7:]:
        phase, t0 = o.split(":")[0], float(o.split(":")[1])
        d = f"{out}/{case}_{phase}"
        os.makedirs(d, exist_ok=True)
        w = df[(df.t >= t0 - pre) & (df.t <= t0 + length + post)]
        w.to_csv(f"{d}/bledar_{tag}.csv", index=False)
    print(f"  {tag}: {len(sys.argv) - 7} windows")
EOF
    rm -rf "$tmp"
  done
fi

echo "=== Figures ($REFERENCE)"
ML="addpath('$REPO/programs/scripts/matlab');"
for c in $CASES; do
  for o in $OUTAGES; do
    phase="${o%%:*}"; t0="${o#*:}"
    d="$OUT/${c}_${phase}"
    if [[ "$REFERENCE" = dune ]]; then
      ML+=" plot_bledar_ml('$d', '$OUT/figures', 'bledar_${c}_${phase}', $t0 - $PRE);"
    else
      mkdir -p "$OUT/figures/${c}_${phase}"
      ML+=" plot_3sigma_ml('$d', 'bledar_', '$OUT/figures/${c}_${phase}', 1, $t0 - $PRE);"
    fi
  done
done
"$MATLAB" -batch "$ML" 2>&1 \
  | { grep -v "Directory access\|Vectorized\|unexpected results\|performance\|matlab:warning\|MATLAB:print\|message again" || true; }

echo "=== Summary"
"$PY" "$REPO/programs/scripts/bledar_outage_summary.py" "$OUT" "$LEN" $CASES -- $OUTAGES
