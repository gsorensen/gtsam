#!/usr/bin/env bash
# Copy updated figures and tables into the thesis, one subfolder for each chapter:
#   <thesis>/figures/updated/ch4_ifac_calib   IFAC WC 2026 / FUSION 2026 Calib (df_flat)
#   <thesis>/figures/updated/ch5_bledar       BLEDAR+ (list empty for now)
#   <thesis>/tables/updated/ch4_ifac_calib    RMSE tables 5.1-5.5 (ifac_calib_rmse_tables.m)
# The tables in their old places are not touched; point the \input lines here.
#
# Existing files are not overwritten; use -f to overwrite them.
# Usage: copy_thesis_figures.sh [-f] [thesis_dir]   (default ~/Dropbox/Apper/Overleaf/GHMS_PhD)
set -euo pipefail

force=0
if [[ "${1:-}" == "-f" ]]; then force=1; shift; fi
thesis="${1:-$HOME/Dropbox/Apper/Overleaf/GHMS_PhD}"

ch4_src=/Volumes/T9/ifac_calib_thesis/figures
ch4_files=(
  ifac_ne_trajectory.pdf          # NE track: RTK, DF Angles + RTK Range
  ifac_velocity.pdf               # velocity: RTK and FUSION estimate
  ifac_angular_rate.pdf           # angular rate: STIM300 and DUNE
  err3s_pos.pdf                   # position error, published vs NED 3-sigma
  err3s_att.pdf                   # attitude error, published vs Euler 3-sigma
  mounting_angles_tukey.pdf       # radio frame, Tukey
  mounting_angles_gmc.pdf         # radio frame, Geman-McClure
  ifac_err_pos_range.pdf          # Fig. 5.5: error and 3-sigma, ESKF NT/FGO GM/FGO TK (Up)
  ifac_err_att_range.pdf          # 3-sigma in Euler angles
  ifac_err_pos_baro.pdf           # Fig. 5.6: as Fig. 5.5, BLE angles + baro
  ifac_err_att_baro.pdf
  ifac_err_vel_range.pdf          # velocity error and 3-sigma (NED), range and baro
  ifac_err_vel_baro.pdf
  calib_err_pos_no_robust_warm.pdf   # Calib position error, offline + online
  calib_err_pos_no_robust_cold.pdf
  calib_err_pos_tukey_m_warm.pdf
  calib_err_pos_tukey_m_cold.pdf
  calib_err_pos_geman_mcclure_warm.pdf
  calib_err_pos_geman_mcclure_cold.pdf
  ifac_est_pos.pdf                # Fig. 5.4: FGO and ESKF estimates vs GT, no robust
  ifac_est_att.pdf
)

ch4_tab_src=/Volumes/T9/ifac_calib_thesis/tables
ch4_tab_files=(
  angle_range_rmse_updated.tex    # Table 5.1: ESKF NT, FGO TK, FGO GM, BLE angles + RTK range
  angle_baro_rmse_updated.tex     # Table 5.2: as 5.1, BLE angles + baro
  rmse_table_noRobust_alt.tex     # Table 5.3: Calib, no robust
  rmse_table_tukeyM.tex           # Table 5.4: Calib, Tukey
  rmse_table_GemanMcClure.tex     # Table 5.5: Calib, Geman-McClure
)

ch5_src=/Volumes/T9/bledar_plus/paper/figures
ch5_files=()                      # to be filled in

copy_set() {  # copy_set <src_dir> <dst_dir> <file>...
  local src="$1" dst="$2"; shift 2
  [[ $# -eq 0 ]] && { echo "  no files listed"; return; }
  [[ -d "$src" ]] || { echo "Missing source folder $src (T9 mounted?)" >&2; exit 1; }
  mkdir -p "$dst"
  for f in "$@"; do
    if [[ ! -f "$src/$f" ]]; then echo "  MISSING  $f"; continue; fi
    if [[ -e "$dst/$f" && $force -eq 0 ]]; then echo "  EXISTS   $f (use -f)"; continue; fi
    cp -X "$src/$f" "$dst/$f" && echo "  copied   $f"
  done
}

[[ -d "$thesis/figures" ]] || { echo "No figures folder in $thesis" >&2; exit 1; }
echo "ch4_ifac_calib:"; copy_set "$ch4_src" "$thesis/figures/updated/ch4_ifac_calib" "${ch4_files[@]}"
echo "ch4_ifac_calib tables:"; copy_set "$ch4_tab_src" "$thesis/tables/updated/ch4_ifac_calib" "${ch4_tab_files[@]}"
echo "ch5_bledar:";     copy_set "$ch5_src" "$thesis/figures/updated/ch5_bledar" ${ch5_files[@]+"${ch5_files[@]}"}
