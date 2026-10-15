#!/usr/bin/env bash
# BLEDAR (real multirotor data, GNSS aiding) with an unknown initial heading:
# run_bledar from the static attitude plus a yaw offset, for several offsets,
# smoother lags and both Lie groups (GM bias), then compare against the DUNE
# attitude (bledar_yaw_init_analysis.py).
#
# Environment:
#   OUT      result dir (default programs/scripts/results/bledar_yaw_init)
#   OFFSETS  initial yaw offsets [deg] (default 0 30 ... 330)
#   LAGS     smoother lags [s] (default "2 5 10")
#   STRIDE   write every Nth row (default 200 = 10 Hz at the 2 kHz IMU rate)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="${BIN:-$REPO/_build/programs/run_bledar}"
OUT="${OUT:-$REPO/programs/scripts/results/bledar_yaw_init}"
OFFSETS="${OFFSETS:-0 30 60 90 120 150 180 210 240 270 300 330}"
LAGS="${LAGS:-2 5 10}"
STRIDE="${STRIDE:-200}"
mkdir -p "$OUT"
source "$REPO/.venv/bin/activate" 2>/dev/null || true

MANIFEST="$OUT/manifest.tsv"; : > "$MANIFEST"
for lag in $LAGS; do
  for off in $OFFSETS; do
    sub="$OUT/lag${lag}_yaw${off}"; mkdir -p "$sub"
    echo "lag $lag s, yaw offset $off deg" >&2
    for preint in se3 se23; do
      "$BIN" --aiding gnss --preint "$preint" --bias gm --init-attitude static \
        --init-yaw-offset "$off" --lag "$lag" --output-stride "$STRIDE" \
        --output-dir "$sub/" > "$sub/log_${preint}.log" 2>&1 \
        || echo "FAIL: lag $lag yaw $off $preint" >&2 &
      s23=""; pose="SE3"; [[ "$preint" = se23 ]] && { s23="_se23"; pose="SE23"; }
      printf '%s\t%s\t%s\t%s\n' "$lag" "$off" "$pose" "$sub/bledar_gm${s23}.csv" >> "$MANIFEST"
    done
    # Two offsets (four runs) in parallel.
    if (( $(jobs -r | wc -l) >= 4 )); then wait; fi
  done
  wait
done
wait
python "$REPO/programs/scripts/bledar_yaw_init_analysis.py" "$MANIFEST" \
  --out-dir "$OUT" | tee "$OUT/summary.txt"
