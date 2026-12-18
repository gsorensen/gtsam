#!/usr/bin/env bash
# Copy the paper files of Sim 1, Sim 2 and the BLEDAR model test from the T9
# drive to the Overleaf project:
#   /Volumes/T9/TAES/<sim>_<ver>/paper/tables/*.tex   -> <Overleaf>/tables/<sim>/
#   /Volumes/T9/TAES/<sim>_<ver>/paper/figures/*.pdf  -> <Overleaf>/figures/<sim>/
#   /Volumes/T9/TAES/bledar_models_v2/paper/...       -> <Overleaf>/{tables,figures}/bledar/
# (sim1_v7: as sim1_v6 (the v5 IMU data with coning/sculling, the nu_rot of
# each mechanisation in the filters; GTSAM, Brossard, Ours, Van Loan, LIEKF and
# ESKF; runs 77 and 82 left out), with the full pose-bias coupling fix;
# sim2_v4: as sim2_v3 (Ours, Brossard and the ECEF ESKF, CB and GM), with the
# same fix; both from run_sim1.sh / run_sim2.sh;
# bledar_models_v2: GNSS-aided BLEDAR outages, six models, from
# run_bledar_models.sh and make_bledar_outputs.m)
# The folders are made on the first real run. Same rules as
# sync_longrange_to_overleaf.sh, which does the copy.
#
# Usage: sync_sims_to_overleaf.sh [-n] [sim1] [sim2] [bledar]
#        (-n: show, do not copy; default sim1 and sim2)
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
  case "$sim" in sim1|sim2|bledar) ;; *) echo "Unknown sim: $sim (expected sim1|sim2|bledar)" >&2; exit 1 ;; esac
  echo "=== $sim"
  case "$sim" in sim1) src=sim1_v7 ;; sim2) src=sim2_v4 ;; bledar) src=bledar_models_v2 ;; esac
  SRC="$T9_ROOT/$src" TABLE_SUBDIR="tables/$sim" FIGURE_SUBDIR="figures/$sim" \
    "$HERE/sync_longrange_to_overleaf.sh" ${DRY[@]+"${DRY[@]}"}
done
