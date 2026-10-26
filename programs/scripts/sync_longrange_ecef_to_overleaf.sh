#!/usr/bin/env bash
# Copy the ECEF long-range paper files from the T9 drive to the Overleaf
# project (run_longrange_all.sh, case tags *_ecef):
#   $SRC/paper/tables/*.tex   -> $OVERLEAF_DIR/tables/longrange_ecef/
#   $SRC/paper/figures/*.pdf  -> $OVERLEAF_DIR/figures_longrange_ecef/
# The folders are made on the first real run. Same rules as
# sync_longrange_to_overleaf.sh, which does the copy.
#
# Usage: sync_longrange_ecef_to_overleaf.sh [-n]     (-n: show, do not copy)
#
# Environment:
#   SRC           storage root (default /Volumes/T9/TAES/longrange_ecef)
#   OVERLEAF_DIR  Overleaf project (default the IEEE TAES Journal Dropbox folder)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC="${SRC:-/Volumes/T9/TAES/longrange_ecef}" \
TABLE_SUBDIR=tables/longrange_ecef FIGURE_SUBDIR=figures_longrange_ecef \
  exec "$HERE/sync_longrange_to_overleaf.sh" "$@"
