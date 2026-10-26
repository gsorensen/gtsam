#!/usr/bin/env bash
# Copy the long-range paper files from the T9 drive to the Overleaf project:
#   $SRC/paper/tables/*.tex   -> $OVERLEAF_DIR/$TABLE_SUBDIR/
#   $SRC/paper/figures/*.pdf  -> $OVERLEAF_DIR/$FIGURE_SUBDIR/
# Only .tex and .pdf files are copied (never the result CSVs). Files with the
# same name are replaced; other files in the destination are not touched.
#
# Usage: sync_longrange_to_overleaf.sh [-n]     (-n: show, do not copy)
#
# Environment:
#   SRC           storage root (default /Volumes/T9/TAES/longrange)
#   OVERLEAF_DIR  Overleaf project (default the IEEE TAES Journal Dropbox folder)
#   TABLE_SUBDIR  table folder in the project (default tables/longrange)
#   FIGURE_SUBDIR figure folder in the project (default figures_longrange)
# sync_longrange_ecef_to_overleaf.sh sets these for the ECEF results.
set -euo pipefail

SRC="${SRC:-/Volumes/T9/TAES/longrange}"
OVERLEAF_DIR="${OVERLEAF_DIR:-/Users/ghms/Dropbox/Apper/Overleaf/IEEE TAES Journal}"
TABLE_SUBDIR="${TABLE_SUBDIR:-tables/longrange}"
FIGURE_SUBDIR="${FIGURE_SUBDIR:-figures_longrange}"
DRY=0
[[ "${1:-}" = -n ]] && DRY=1

[[ -d "$SRC/paper" ]] || { echo "Not found: $SRC/paper (is the T9 connected?)" >&2; exit 1; }
[[ -d "$OVERLEAF_DIR" ]] || { echo "Not found: $OVERLEAF_DIR" >&2; exit 1; }

copy() {  # copy <src dir> <pattern> <dest dir>
  local from="$1" pat="$2" to="$3" n=0
  [[ "$DRY" = 1 ]] || mkdir -p "$to"
  for f in "$from"/$pat; do
    [[ -e "$f" ]] || continue
    case "$(basename "$f")" in ._*) continue ;; esac   # macOS metadata files
    n=$((n + 1))
    if [[ "$DRY" = 1 ]]; then
      echo "would copy $(basename "$f") -> $to/"
    else
      cp -X "$f" "$to/"   # -X: no extended attributes
    fi
  done
  echo "$n file(s): $from/$pat -> $to/"
}

copy "$SRC/paper/tables"  "*.tex" "$OVERLEAF_DIR/$TABLE_SUBDIR"
copy "$SRC/paper/figures" "*.pdf" "$OVERLEAF_DIR/$FIGURE_SUBDIR"
