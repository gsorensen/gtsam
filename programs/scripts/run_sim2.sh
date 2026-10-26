#!/usr/bin/env bash
# Sim 2 of the paper: long-range fixed-wing flight in ECEF (rotating WGS-84
# Earth, J2 gravity) with a FOG IMU, GNSS at 1 Hz and four outages
# (60/120/300/600 s); one IMU factor across each outage, with gravity along
# the path and the gravity gradient. Compares the GM and CB bias models
# (SE3 and SE23). Runs run_longrange_all.sh for the case fog_nom_gnss_ecef
# with ROOT as the storage root, then adds the NEES table:
#   ROOT/results/fog_nom_gnss_ecef/   result CSVs, rmse_longrange_*.tsv,
#                                     consistency_fog_nom_gnss_ecef.txt
#   ROOT/paper/tables/                LaTeX tables (rmse_all, rmse_outage,
#                                     pos_end, pos_hv)
#   ROOT/paper/figures/               run 01 and outage figures
#
# Environment:
#   MC_RUNS   Monte Carlo runs (default 20)
#   ROOT      storage root (default /Volumes/T9/TAES/sim2)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MC_RUNS="${MC_RUNS:-20}"
ROOT="${ROOT:-/Volumes/T9/TAES/sim2}"
CASE=fog_nom_gnss_ecef

CASES="$CASE" MC_RUNS="$MC_RUNS" T9_ECEF_DIR="$ROOT" \
  "$REPO/programs/scripts/run_longrange_all.sh"

echo "=== sim2: NEES" >&2
"$REPO/.venv/bin/python" "$REPO/programs/scripts/longrange_consistency.py" \
  "$REPO/programs/scripts/results/longrange_$CASE/manifest_$CASE.tsv" \
  > "$ROOT/results/$CASE/consistency_$CASE.txt"
cat "$ROOT/results/$CASE/consistency_$CASE.txt" >&2
