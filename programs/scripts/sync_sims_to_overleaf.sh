#!/usr/bin/env bash
# Copy the paper files of Sim 1 and Sim 2 from the T9 drive to the Overleaf
# project:
#   /Volumes/T9/TAES/<sim>_<ver>/paper/tables/*.tex   -> <Overleaf>/tables/<sim>/
#   /Volumes/T9/TAES/<sim>_<ver>/paper/figures/*.pdf  -> <Overleaf>/figures/<sim>/
# (sim1_v6: the v5 IMU data (coning/sculling, the nu_rot of each mechanisation
# in the filters), GTSAM, Brossard, Ours, Van Loan, LIEKF and ESKF, runs 77 and
# 82 left out;
# sim2_v3: Ours, Brossard and the ECEF ESKF, CB and GM, from run_sim2.sh)
# The folders are made on the first real run. Same rules as
# sync_longrange_to_overleaf.sh, which does the copy.
#
# Usage: sync_sims_to_overleaf.sh [-n] [sim1] [sim2]   (-n: show, do not copy;
#        default both)
#
# Environment:
#   T9_ROOT       parent of the sim folders (default /Volumes/T9/TAES)
#   OVERLEAF_DIR  Overleaf project (default the IEEE TAES Journal Dropbox folder)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
T9_ROOT="${T9_ROOT:-/Volumes/T9/TAES}"
DRY=()
[[ "${1:-}" = -n ]] && { DRY=(-n); shift; }
SIMS=("$@"); [[ ${#SIMS[@]} -gt 0 ]] || SIMS=(sim1 sim2)

for sim in "${SIMS[@]}"; do
  case "$sim" in sim1|sim2) ;; *) echo "Unknown sim: $sim (expected sim1|sim2)" >&2; exit 1 ;; esac
  echo "=== $sim"
  case "$sim" in sim1) ver=v6 ;; sim2) ver=v3 ;; esac
  SRC="$T9_ROOT/${sim}_${ver}" TABLE_SUBDIR="tables/$sim" FIGURE_SUBDIR="figures/$sim" \
    "$HERE/sync_longrange_to_overleaf.sh" ${DRY[@]+"${DRY[@]}"}
done
