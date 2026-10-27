#!/usr/bin/env bash
# Generate, run and store all long-range cases, one case at a time:
#   1. run_longrange_simulation.m makes the input CSVs on the internal disk
#      (about 15.5 GB for 100 runs) and the flight-path figures on T9_DIR,
#   2. run_longrange_matrix.sh runs the fixed-lag smoother on them and makes
#      tables and figures,
#   3. the results are copied to the storage root, split in two parts:
#        T9_DIR/paper/tables/   LaTeX tables          (copy to Overleaf)
#        T9_DIR/paper/figures/  PDF figures            (copy to Overleaf)
#        T9_DIR/results/<tag>/  result CSVs, logs, manifests, .tsv and
#                               png/svg previews (not for Overleaf),
#   4. the input CSVs of the case are deleted. The seeds are fixed, so the
#      generator makes the same inputs again if they are needed.
#
# Environment:
#   CASES    case tags <imu>_<nom|obs>[_gnss|_single] (default "fog_nom_gnss
#            fog_obs_gnss"); without _gnss: the original RTK data sets;
#            _single: RTK data and a smoother lag of 10 s, the settings of the
#            14 Oct single-factor runs (fog_nom_single, fog_obs_single);
#            _ecef after _gnss (for example fog_nom_gnss_ecef): ECEF data of
#            run_longrange_ecef_simulation.m, run with --frame ecef, and
#            stored under T9_ECEF_DIR (no flight figures)
#   MC_RUNS  Monte Carlo runs for each case (default 100)
#   T9_DIR   storage root (default /Volumes/T9/TAES/longrange)
#   T9_ECEF_DIR  storage root of the _ecef cases (default
#            /Volumes/T9/TAES/longrange_ecef)
#   DATA_DIR local input CSV dir (default parnav_ins_simulator/data)
#   MATLAB   MATLAB binary (default /Applications/MATLAB_R2025b.app/bin/matlab)
#   KEEP_INPUTS  1 to keep the input CSVs (default 0)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SIM_DIR="${SIM_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/ins_mekf}"
CASES="${CASES:-fog_nom_gnss fog_obs_gnss}"
MC_RUNS="${MC_RUNS:-100}"
T9_DIR="${T9_DIR:-/Volumes/T9/TAES/longrange}"
T9_ECEF_DIR="${T9_ECEF_DIR:-/Volumes/T9/TAES/longrange_ecef}"
DATA_DIR="${DATA_DIR:-/Users/ghms/ws/ntnu/parnav_ins_simulator/data}"
MATLAB="${MATLAB:-/Applications/MATLAB_R2025b.app/bin/matlab}"

[[ -d "$T9_DIR" ]] || { echo "Storage dir not found: $T9_DIR" >&2; exit 1; }
mkdir -p "$T9_DIR/results" "$T9_DIR/figures_flight" "$T9_DIR/paper/tables" \
  "$T9_DIR/paper/figures"

for tag in $CASES; do
  aiding=rtk; base="$tag"; lag=""; suffix=""; frame=ned; store="$T9_DIR"
  generator=run_longrange_simulation
  [[ "$tag" == *_ecef ]] && { frame=ecef; base="${tag%_ecef}"; store="$T9_ECEF_DIR"
    generator=run_longrange_ecef_simulation; }
  [[ "$base" == *_gnss ]] && { aiding=gnss; base="${base%_gnss}"; }
  [[ "$tag" == *_single ]] && { base="${tag%_single}"; lag=10; suffix=_single; }
  dtag="$base"; [[ "$aiding" = gnss ]] && dtag="${base}_gnss"  # input file tag
  [[ "$frame" = ecef ]] && dtag="${dtag}_ecef"
  imu="${base%_*}"; ptag="${base#*_}"
  case "$ptag" in nom) profile=nominal ;; obs) profile=observable ;;
    *) echo "Unknown case tag: $tag" >&2; exit 1 ;; esac
  # Flight figures depend only on the profile: make them with the FOG cases.
  save_fig=false; [[ "$imu" = fog && "$frame" = ned ]] && save_fig=true
  mkdir -p "$store/results" "$store/figures_flight" "$store/paper/tables" \
    "$store/paper/figures"

  need_gb=$(( MC_RUNS * 16 / 100 + 1 ))
  free_gb=$(df -g "$DATA_DIR" | awk 'NR==2 {print $4}')
  (( free_gb > need_gb )) || { echo "$tag: need ~${need_gb} GB, only ${free_gb} GB free" >&2; exit 1; }

  echo "=== $tag: generate $MC_RUNS runs" >&2
  (cd "$SIM_DIR" && "$MATLAB" -batch "manoeuvre_mode='$profile'; imu_grades={'$imu'}; aiding='$aiding'; \
num_mc_runs=$MC_RUNS; data_dir='$DATA_DIR'; fig_dir='$store/figures_flight'; \
save_figures=$save_fig; $generator") 2>&1 | { grep -v "^Saved .*_noisy_biased" || true; } >&2

  echo "=== $tag: run" >&2
  out="$REPO/programs/scripts/results/longrange_$tag"
  rm -rf "$out"   # old results of this case only
  AIDING="$aiding" IMU="$imu" PROFILE="$profile" DATA_DIR="$DATA_DIR" MC_RUNS="$MC_RUNS" OUT="$out" \
    LAG="$lag" TAG_SUFFIX="$suffix" FRAME="$frame" \
    "$REPO/programs/scripts/run_longrange_matrix.sh" 2>&1 | { grep -v "run [0-9]*/\|^saved" || true; } >&2

  echo "=== $tag: copy results to $store" >&2
  # Paper files: tables and PDF figures only (small, for Overleaf).
  # -X: no extended attributes, so macOS writes no ._ files on exFAT.
  cp -X "$out"/tables/*.tex "$store/paper/tables/"
  cp -X "$out"/figures/*.pdf "$store/paper/figures/"
  [[ "$imu" = fog && "$frame" = ned ]] && cp -X "$store"/figures_flight/longrange_flight_"$ptag"_*.pdf \
    "$store/paper/figures/"
  # Everything else (CSVs, logs, manifests, png/svg previews).
  rm -rf "$store/results/$tag"
  mkdir -p "$store/results/$tag"
  (cd "$out" && find . -type f ! -path './tables/*' ! -name '*.pdf' \
     ! -name 'figures_appendix*.tex' | cpio -pdm "$store/results/$tag" 2>/dev/null)
  n_src=$(cd "$out" && find . -type f ! -path './tables/*' ! -name '*.pdf' \
     ! -name 'figures_appendix*.tex' | wc -l)
  n_dst=$(find "$store/results/$tag" -type f ! -name '._*' | wc -l)
  [[ "$n_src" -eq "$n_dst" ]] || { echo "$tag: copy incomplete ($n_dst of $n_src files)" >&2; exit 1; }

  if [[ "${KEEP_INPUTS:-0}" != 1 ]]; then
    echo "=== $tag: delete input CSVs" >&2
    find "$DATA_DIR" -maxdepth 1 -name "longrange_${dtag}_[0-9]*_cpp.csv" -delete
  fi
done
for d in "$T9_DIR" "$T9_ECEF_DIR"; do   # macOS metadata files on exFAT
  [[ -d "$d" ]] && find "$d" -name '._*' -delete
done
echo "Done. For Overleaf: $T9_DIR/paper/{tables,figures}. Results: $T9_DIR/results." >&2
