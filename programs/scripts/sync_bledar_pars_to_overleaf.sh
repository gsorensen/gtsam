#!/usr/bin/env bash
# Copy the BLEDAR PARS paper files to the Overleaf project:
#   $SRC/figures/bledar_pars_error_3sigma.pdf -> $OVERLEAF_DIR/figures/bledar_pars/
#   $SRC/tables/*.tex                         -> $OVERLEAF_DIR/tables/bledar_pars/
# Only these .pdf and .tex files are copied (never the result CSVs). Files with
# the same name are replaced; other files in the destination are not touched.
#
# Make the files first (from the repository root):
#   ./run_bledar.sh --aiding pars --output-dir programs/scripts/results/bledar_pars
#   matlab -batch "addpath('programs/scripts/matlab'); plot_bledar_ml( ...
#     'programs/scripts/results/bledar_pars', ...
#     'programs/scripts/results/bledar_pars/figures', 'bledar_pars', 400)"
#   python programs/scripts/bledar_pars_table.py programs/scripts/results/bledar_pars \
#     programs/scripts/results/bledar_pars/tables/bledar_pars_rmse_table.tex 400
#
# Usage: sync_bledar_pars_to_overleaf.sh [-n]     (-n: show, do not copy)
#
# Environment:
#   SRC           result folder (default programs/scripts/results/bledar_pars)
#   OVERLEAF_DIR  Overleaf project (default the IEEE TAES Journal Dropbox folder)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SRC="${SRC:-$REPO/programs/scripts/results/bledar_pars}"
OVERLEAF_DIR="${OVERLEAF_DIR:-/Users/ghms/Dropbox/Apper/Overleaf/IEEE TAES Journal}"
DRY=0
[[ "${1:-}" = -n ]] && DRY=1

[[ -d "$SRC" ]] || { echo "Not found: $SRC" >&2; exit 1; }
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

copy "$SRC/figures" "bledar_pars_error_3sigma.pdf" "$OVERLEAF_DIR/figures/bledar_pars"
copy "$SRC/tables"  "*.tex"                        "$OVERLEAF_DIR/tables/bledar_pars"
