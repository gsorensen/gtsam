#!/usr/bin/env bash
# Copy the bledar_plus paper files from the T9 drive to the Overleaf project:
#   /Volumes/T9/bledar_plus/paper/tables/*.tex   -> <Overleaf>/tables/bledar_plus/
#   /Volumes/T9/bledar_plus/paper/figures/*.pdf  -> <Overleaf>/figures/bledar_plus/
# Same rules as sync_longrange_to_overleaf.sh, which does the copy.
#
# The Overleaf project is not decided yet: set OVERLEAF_DIR, or change the
# default below when the project exists.
#
# Usage: sync_bledar_plus_to_overleaf.sh [-n]   (-n: show, do not copy)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OVERLEAF_DIR="${OVERLEAF_DIR:-/Users/ghms/Dropbox/Apper/Overleaf/PROJECT_NAME_PENDING}"
SRC="${SRC:-/Volumes/T9/bledar_plus}" OVERLEAF_DIR="$OVERLEAF_DIR" \
  TABLE_SUBDIR="tables/bledar_plus" FIGURE_SUBDIR="figures/bledar_plus" \
  "$HERE/sync_longrange_to_overleaf.sh" "$@"
