#!/usr/bin/env bash
# Run run_bledar_plus on the 2026-11-03 data set (T9) and make the paper files.
#
# Cases (times are drone Sentiboard TOV [s]):
#   Flight 2: start 10 s before take-off (1053.4 s), 150 s GNSS, handover at
#             1193 s, end 1700 s. DF+CS against DUNE.
#   Flight 4: start 50 s before take-off (286.1 s), handover at take-off, to
#             the end of the log. DF+CS, CS multilateration and UWB
#             multilateration against DUNE.
#
# Input:  $ROOT/data/f<F>/*.csv (export_t9_estimation.m in parnav-scripts;
#         run with -e to make them first).
# Output: $ROOT/results/f<F>/{est,nis}_<mode>.csv and log_<mode>.txt,
#         $ROOT/paper/figures/*.pdf, $ROOT/paper/tables/*.tex.
#
# Usage: run_bledar_plus.sh [-e]   (-e: run the MATLAB export first)
# Environment: ROOT (default /Volumes/T9/bledar_plus)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ROOT="${ROOT:-/Volumes/T9/bledar_plus}"
BIN="$REPO/_build/programs/run_bledar_plus"
PP=/Users/ghms/ws/ntnu/parnav/parnav-scripts/post_processing
MATLAB=/Applications/MATLAB_R2025b.app/bin/matlab

[[ -d "$(dirname "$ROOT")" ]] || { echo "Not found: $(dirname "$ROOT") (is the T9 connected?)" >&2; exit 1; }
if [[ "${1:-}" = -e ]]; then
  (cd "$PP" && "$MATLAB" -batch export_t9_estimation)
fi
cmake --build "$REPO/_build" --target run_bledar_plus -j8

# flight mode start handover end
CASES=(
  "2 dfcs 1043 1193 1700"
  "4 dfcs 236 286 1e12"
  "4 cs 236 286 1e12"
  "4 uwb 236 286 1e12"
)
PLOT=()
for c in "${CASES[@]}"; do
  read -r f mode t0 tho t1 <<<"$c"
  out="$ROOT/results/f$f"
  mkdir -p "$out"
  echo "=== Flight $f, $mode"
  "$BIN" --data-dir "$ROOT/data/f$f" --output-dir "$out" --mode "$mode" \
    --start "$t0" --handover "$tho" --end "$t1" | tee "$out/log_$mode.txt" | tail -2
  PLOT+=("$f:$mode:$tho")
done

"$REPO/.venv/bin/python" "$REPO/programs/scripts/plot_bledar_plus.py" \
  "$ROOT/results" "$ROOT/data" "$ROOT/paper" "$(IFS=,; echo "${PLOT[*]}")" |
  tee "$ROOT/results/summary.txt"
