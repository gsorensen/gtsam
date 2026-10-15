#!/usr/bin/env bash
# BLEDAR (GNSS aiding) started in flight with an unknown heading: for each
# start time T, the initial state is the converged reference run at T (from
# run_bledar_yaw_init.sh: lag 10 s, SE23, no offset) plus a yaw offset, with
# the prior sigma INIT_SIGMA. Runs both Lie groups (GM) at several lags, then
# bledar_flight_start_analysis.py.
#
# Environment:
#   REF      reference result CSV (default .../bledar_yaw_init/lag10_yaw0/bledar_gm_se23.csv)
#   OUT      result dir (default programs/scripts/results/bledar_flight_start)
#   STARTS   start times [s] (default "540 720 1080 1260": horizontal motion)
#   OFFSETS  initial yaw offsets [deg] (default 0 30 ... 330)
#   LAGS     smoother lags [s] (default "2 5 10")
#   INIT_SIGMA  attitude prior sigma r,p,y [deg] (default 2,2,90)
#   STRIDE   write every Nth row (default 200 = 10 Hz)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="${BIN:-$REPO/_build/programs/run_bledar}"
REF="${REF:-$REPO/programs/scripts/results/bledar_yaw_init/lag10_yaw0/bledar_gm_se23.csv}"
OUT="${OUT:-$REPO/programs/scripts/results/bledar_flight_start}"
STARTS="${STARTS:-540 720 1080 1260}"
OFFSETS="${OFFSETS:-0 30 60 90 120 150 180 210 240 270 300 330}"
LAGS="${LAGS:-2 5 10}"
INIT_SIGMA="${INIT_SIGMA:-2,2,90}"
STRIDE="${STRIDE:-200}"
mkdir -p "$OUT"
source "$REPO/.venv/bin/activate" 2>/dev/null || true
[[ -f "$REF" ]] || { echo "Reference run not found: $REF (run run_bledar_yaw_init.sh)" >&2; exit 1; }

MANIFEST="$OUT/manifest.tsv"; : > "$MANIFEST"
for T in $STARTS; do
  # Initial state at T from the reference run: pn,pe,pd,vn,ve,vd,roll,pitch,yaw.
  STATE=$(python -I - "$REF" "$T" <<'EOF'
import sys, numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1]); T = float(sys.argv[2])
r = d.iloc[(d.t - T).abs().argmin()]
v = [r.pos_n, r.pos_e, r.pos_d, r.vel_n, r.vel_e, r.vel_d,
     np.degrees(r.roll), np.degrees(r.pitch), np.degrees(r.yaw)]
print(",".join(f"{x:.6f}" for x in v))
EOF
)
  for lag in $LAGS; do
    for off in $OFFSETS; do
      sub="$OUT/start${T}_lag${lag}_yaw${off}"; mkdir -p "$sub"
      echo "start $T s, lag $lag s, yaw offset $off deg" >&2
      for preint in se3 se23; do
        "$BIN" --aiding gnss --preint "$preint" --bias gm --start-time "$T" \
          --init-state "$STATE" --init-yaw-offset "$off" \
          --init-att-sigma "$INIT_SIGMA" --lag "$lag" --output-stride "$STRIDE" \
          --output-dir "$sub/" > "$sub/log_${preint}.log" 2>&1 \
          || echo "FAIL: start $T lag $lag yaw $off $preint" >&2 &
        s23=""; pose="SE3"; [[ "$preint" = se23 ]] && { s23="_se23"; pose="SE23"; }
        printf '%s\t%s\t%s\t%s\t%s\n' "$T" "$lag" "$off" "$pose" \
          "$sub/bledar_gm${s23}.csv" >> "$MANIFEST"
      done
      if (( $(jobs -r | wc -l) >= 4 )); then wait; fi
    done
  done
done
wait
python "$REPO/programs/scripts/bledar_flight_start_analysis.py" "$MANIFEST" \
  --ref "$REF" --out-dir "$OUT" | tee "$OUT/summary.txt"
