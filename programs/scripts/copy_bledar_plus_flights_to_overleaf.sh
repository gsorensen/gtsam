#!/usr/bin/env bash
# Copy the flight 2, 3 and 4 paper files of run_bledar_plus from the T9 drive
# to the BLEDAR Plus Overleaf project:
#   figures -> <Overleaf>/figures/bledar_plus/
#     bledar_plus_locators.pdf (plot_bledar_plus_f2_f4.m), bledar_plus_f2a_dop.pdf, bledar_plus_f3_dop.pdf, bledar_plus_f4_dop.pdf (also plot_bledar_plus_f2_f4.m)
#     bledar_plus_f2{a,b,c}_err_all.pdf   (plot_bledar_plus_f2_f4.m)
#     bledar_plus_f3_err_all.pdf, bledar_plus_f3_ne.pdf   (plot_bledar_plus_f3.m)
#     bledar_plus_f4{s,l}_err_all.pdf     (plot_bledar_plus_paper.m)
#     bledar_plus_f{2a,2b,2c,3,4s,4l}_err_{pos,vel,att}.pdf   (plot_bledar_plus_f2_f4.m, 3 x 1)
#   tables  -> <Overleaf>/tables/bledar_plus/
#     bledar_plus_f{2,2a,3,4}_rmse_rtk.tex   (f2a: paper table, 2a only)
#     bledar_plus_rmse_{pos,vel,att}.tex     (one state, flights 2a, 3, 4s, 4l)
# Also the firmware flow figures and the CS rate table of parnav-nrf-apps
# (docs/figures/article, IEEE size, not on the T9; copied first):
#   figures -> df_flow.pdf, cs_ipt_flow.pdf, cs_ras_flow.pdf,
#              cs_multiranging_flow.pdf, cs_multiranging_timing.pdf
#   tables  -> cs_rate_table.tex
# Files with the same name are replaced; other files are not touched.
#
# Usage: copy_bledar_plus_flights_to_overleaf.sh [-n]   (-n: show, do not copy)
# Environment: SRC (default /Volumes/T9/bledar_plus), NRF_FIG, OVERLEAF_DIR
set -euo pipefail

SRC="${SRC:-/Volumes/T9/bledar_plus}/paper"
NRF_FIG="${NRF_FIG:-/Users/ghms/ws/ntnu/parnav/parnav-nrf-apps/docs/figures/article}"
OVERLEAF_DIR="${OVERLEAF_DIR:-/Users/ghms/Dropbox/Apper/Overleaf/BLEDAR Plus}"
DRY=0
[[ "${1:-}" = -n ]] && DRY=1

FIGURES=(bledar_plus_locators.pdf bledar_plus_f2a_dop.pdf bledar_plus_f3_dop.pdf bledar_plus_f4_dop.pdf
         bledar_plus_f2a_err_all.pdf bledar_plus_f2b_err_all.pdf bledar_plus_f2c_err_all.pdf
         bledar_plus_f3_err_all.pdf bledar_plus_f3_ne.pdf bledar_plus_f4s_err_all.pdf
         bledar_plus_f4l_err_all.pdf
         $(for g in 2a 2b 2c 3 4s 4l; do for s in pos vel att; do echo bledar_plus_f${g}_err_${s}.pdf; done; done))
TABLES=(bledar_plus_f2_rmse_rtk.tex bledar_plus_f2a_rmse_rtk.tex bledar_plus_f3_rmse_rtk.tex
        bledar_plus_f4_rmse_rtk.tex bledar_plus_rmse_pos.tex bledar_plus_rmse_vel.tex
        bledar_plus_rmse_att.tex)
FLOW_FIGURES=(df_flow.pdf cs_ipt_flow.pdf cs_ras_flow.pdf cs_multiranging_flow.pdf
              cs_multiranging_timing.pdf)
FLOW_TABLES=(cs_rate_table.tex)

[[ -d "$OVERLEAF_DIR" ]] || { echo "Not found: $OVERLEAF_DIR" >&2; exit 1; }

copy() {  # copy <src dir> <dest dir> <file>...
  local from="$1" to="$2"; shift 2
  [[ "$DRY" = 1 ]] || mkdir -p "$to"
  for f in "$@"; do
    [[ -f "$from/$f" ]] || { echo "Missing: $from/$f" >&2; exit 1; }
    local state=new
    [[ -f "$to/$f" ]] && state=replace
    if [[ "$DRY" = 1 ]]; then
      echo "would copy ($state) $f"
    else
      cp -X "$from/$f" "$to/"   # -X: no extended attributes
      echo "copied ($state) $f"
    fi
  done
}

copy "$NRF_FIG" "$OVERLEAF_DIR/figures/bledar_plus" "${FLOW_FIGURES[@]}"
copy "$NRF_FIG" "$OVERLEAF_DIR/tables/bledar_plus" "${FLOW_TABLES[@]}"

[[ -d "$SRC" ]] || { echo "Not found: $SRC (is the T9 connected?)" >&2; exit 1; }
copy "$SRC/figures" "$OVERLEAF_DIR/figures/bledar_plus" "${FIGURES[@]}"
copy "$SRC/tables" "$OVERLEAF_DIR/tables/bledar_plus" "${TABLES[@]}"
