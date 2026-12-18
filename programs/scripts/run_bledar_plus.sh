#!/usr/bin/env bash
# Run run_bledar_plus on the 2026-11-03 data set (T9) and make the paper files.
#
# Cases (times are drone Sentiboard TOV [s]):
#   Flight 2: three sub-flights (data/f2a, f2b, f2c; take-off 1054.4, 1360.4
#             and 1711.4 s, 1 m / 5 s rule as flights 3 and 4). Start 10 s
#             before take-off, 150 s GNSS, then aided to the landing (1293.4,
#             1688.4 and 1969.4 s, t9_subflights as the usable_t9 report).
#             DF+CS and DF+baro. The drone moves and stands at
#             another tilt at the start: --v0-gnss and --level-at-start.
#   Flight 4: start 50 s before take-off (286.1 s), handover at take-off.
#             Group 4s to the end of the R5 CS (561 s), group 4l to the end
#             of the log (DF+CS with R1). DF+CS, CS and UWB multilateration.
#   Flight 5: IPT CS. Start 50 s before take-off (157.2 s), handover at
#             take-off, to the end of the log. DF+CS, CS and UWB
#             multilateration.
#   Flight 4 CS reflector calibration (results/f4_bcn), see below.
#
# Input:  $ROOT/data/f<F>/*.csv (export_t9_estimation.m in parnav-scripts;
#         run with -e to make them first).
# Output: $ROOT/results/f<F>/{est,nis}_<mode>.csv and log_<mode>.txt,
#         $ROOT/paper/figures/*.pdf, $ROOT/paper/tables/*.tex
#         (plot_bledar_plus_paper.m: paper figures against RTK).
#
# Usage: run_bledar_plus.sh [-e]   (-e: run the MATLAB export first)
# Environment: ROOT (default /Volumes/T9/bledar_plus)
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ROOT="${ROOT:-/Volumes/T9/bledar_plus}"
BIN="$REPO/_build/programs/run_bledar_plus"
PP=/Users/ghms/ws/ntnu/parnav/parnav-scripts/post_processing
MATLAB=/Applications/MATLAB_R2025b.app/bin/matlab

[[ -d "$(dirname "$ROOT")" ]] || { echo "Not found: $(dirname "$ROOT") (is the T9 connected?)" >&2; exit 1; }
if [[ "${1:-}" = -e ]]; then
  (cd "$PP" && "$MATLAB" -batch export_t9_estimation)
fi
cmake --build "$REPO/_build" --target run_bledar_plus -j8

# Measurement sigmas and range offsets, one set per case.
# - CS and UWB: robust std of the residuals against RTK in the aided phase
#   (tune_bledar_plus_sigmas.py). Flight 4: CS 1.27 m, UWB 0.24 m, with the
#   median residual of each reflector / anchor subtracted as a constant
#   offset (in-sample calibration against the same RTK).
# - Flight 2 CS: works only near the ground station (< ~50 m) and has no
#   multi-range. It uses the raw Bayesian R5 ranges with the alias nearest to
#   the prediction and a NIS gate of 6.63 (chi2(1), 99 %), sigma 3 m, and the
#   ground offset 2.57 m (--cs-raw --cs-gate). This is fragile: sigma 2 m
#   diverges, and wrong aliases pass the gate after the far legs.
# - Flight 2 DF+baro: DF az/el and the DUNE barometer (sigma 1 m, pressure
#   bias from the GNSS height in the 30 s before the handover). DF 1-3 deg
#   diverges.
# - DF: 5 deg (run_bledar). The RTK residual std (flight 4: 2.91/1.30 deg,
#   flight 2: 0.93/0.92 deg) makes DF+CS drift with Geman-McClure c = 1.
# - Heading: the dual-antenna heading is about 3.3 deg above the IMU yaw
#   (GNSS position only, --no-heading). The offset is not removed: with it,
#   flight 2 DF+baro and DF+CS depend strongly on small changes.
CSO4=2.663,2.582,2.010,2.139,3.624   # CS R1..R5 [m]
UWO4=1.465,1.253,1.576,1.534,1.241   # UWB anchors 1..5 [m]
# Flight 5 (IPT, Bayesian CS): CS 1.30 m, UWB 0.29 m, offsets as flight 4
# (median residual against the flight 5 RTK, in-sample).
CSO5=2.905,2.996,2.075,2.190,3.768
UWO5=1.429,1.299,1.662,1.565,1.283
# Flight 3 (MC landing): the R5 CS (at the DF array) has data only until
# 694 s. CS 1.19 m, offsets: median residual against the flight 3 RTK from
# the handover (in-sample, make_f3_synthetic_cs.m). Two DF+CS variants:
#   3     DF + CS to R3 (the reflector with the most ranges, --dfcs-link 3),
#         and CS multilateration;
#   3syn  DF + a synthetic R5 range (data/f3/cs_synth.csv): RTK range to the
#         array plus the R3 residual minus its median, offset 0.
# Flight 3 CS multilateration uses Geman-McClure c = 3: CS stops for most
# of 960-1100 s near the top (230-308 m, HDOP 15-20). With c = 1 the
# kernel then rejects all ranges and the run diverges (11 km); c >= 2
# recovers (c = 3: horizontal RMSE 10 m).
CSO3=2.741,2.644,2.192,2.477,3.613
Z=0,0,0,0,0
# group flight mode start handover end az_deg el_deg cs uwb cs_offsets
# uwb_offsets extra (options joined with +, - for none). Results go to
# results/f<group>. Flight 4 groups:
#   4s  until the R5 CS (ground station) stops at 560.7 s: DF+CS with R5,
#       CS and UWB multilateration over the same window;
#   4l  full flight: DF+CS with R1 (the reflector with the most CS data,
#       --dfcs-link 1), CS and UWB multilateration.
CASES=(
  "2a 2a dfcs 1044.37 1194.37 1293.37 5 5 3.0 0.24 0,0,0,0,2.57 $Z --cs-raw+--cs-gate+6.63+--v0-gnss+--level-at-start"
  "2a 2a dfbaro 1044.37 1194.37 1293.37 5 5 3.0 0.24 $Z $Z --baro-sigma+1+--v0-gnss+--level-at-start"
  "2b 2b dfcs 1350.37 1500.37 1688.37 5 5 3.0 0.24 0,0,0,0,2.57 $Z --cs-raw+--cs-gate+6.63+--v0-gnss+--level-at-start"
  "2b 2b dfbaro 1350.37 1500.37 1688.37 5 5 3.0 0.24 $Z $Z --baro-sigma+1+--v0-gnss+--level-at-start"
  "2c 2c dfcs 1701.37 1851.37 1969.37 5 5 3.0 0.24 0,0,0,0,2.57 $Z --cs-raw+--cs-gate+6.63+--v0-gnss+--level-at-start"
  "2c 2c dfbaro 1701.37 1851.37 1969.37 5 5 3.0 0.24 $Z $Z --baro-sigma+1+--v0-gnss+--level-at-start"
  "4s 4 dfcs 236 286 561 5 5 1.27 0.24 $CSO4 $UWO4 -"
  "4s 4 cs 236 286 561 5 5 1.27 0.24 $CSO4 $UWO4 -"
  "4s 4 uwb 236 286 561 5 5 1.27 0.24 $CSO4 $UWO4 -"
  "4l 4 dfcs 236 286 1e12 5 5 1.27 0.24 $CSO4 $UWO4 --dfcs-link+1"
  "4l 4 cs 236 286 1e12 5 5 1.27 0.24 $CSO4 $UWO4 -"
  "4l 4 uwb 236 286 1e12 5 5 1.27 0.24 $CSO4 $UWO4 -"
  "5 5 dfcs 107.19 157.19 1e12 5 5 1.30 0.29 $CSO5 $UWO5 -"
  "5 5 cs 107.19 157.19 1e12 5 5 1.30 0.29 $CSO5 $UWO5 -"
  "5 5 uwb 107.19 157.19 1e12 5 5 1.30 0.29 $CSO5 $UWO5 -"
  "3 3 dfcs 466.54 516.54 1e12 5 5 1.19 0.24 $CSO3 $Z --dfcs-link+3"
  "3 3 cs 466.54 516.54 1e12 5 5 1.19 0.24 $CSO3 $Z --gm-c+3"
  "3syn 3 dfcs 466.54 516.54 1e12 5 5 1.19 0.24 $Z $Z --cs-file+cs_synth.csv"
)
PLOT=()
for c in "${CASES[@]}"; do
  read -r grp f mode t0 tho t1 saz sel scs suwb cso uwo extra <<<"$c"
  EXTRA=(); [[ "$extra" = - ]] || read -r -a EXTRA <<<"${extra//+/ }"
  out="$ROOT/results/f$grp"
  mkdir -p "$out"
  echo "=== Group $grp (flight $f), $mode"
  "$BIN" --data-dir "$ROOT/data/f$f" --output-dir "$out" --mode "$mode" \
    --start "$t0" --handover "$tho" --end "$t1" --df-az-sigma "$saz" \
    --df-el-sigma "$sel" --cs-sigma "$scs" --uwb-sigma "$suwb" --cs-offsets "$cso" \
    --uwb-offsets "$uwo" ${EXTRA[@]+"${EXTRA[@]}"} | tee "$out/log_$mode.txt" | tail -2
  PLOT+=("$grp:$mode:$tho")
done

# Online calibration of the CS reflectors (flight 4, mode cs): GNSS until
# take-off + 60 s (346.06 s), then CS only. Three runs in results/f4_bcn:
#   est    reflector positions estimated (--estimate-beacons), offsets 0
#   fix0   surveyed reflector positions, offsets 0
#   fixcal surveyed reflector positions, calibrated offsets (in-sample)
for v in est fix0 fixcal; do
  out="$ROOT/results/f4_bcn/$v"
  mkdir -p "$out"
  case $v in
    est) X=(--estimate-beacons --cs-offsets "$Z") ;;
    fix0) X=(--cs-offsets "$Z") ;;
    fixcal) X=(--cs-offsets "$CSO4") ;;
  esac
  echo "=== Flight 4, CS reflector calibration: $v"
  "$BIN" --data-dir "$ROOT/data/f4" --output-dir "$out" --mode cs --start 236 \
    --handover 346.06 --end 1e12 --cs-sigma 1.27 "${X[@]}" | tee "$out/log_cs.txt" | tail -2
done

"$REPO/.venv/bin/python" "$REPO/programs/scripts/plot_bledar_plus.py" \
  "$ROOT/results" "$ROOT/data" "$ROOT/paper" "$(IFS=,; echo "${PLOT[*]}")" |
  tee "$ROOT/results/summary.txt"

# DOP along the RTK trajectory, with the RTK residual sigmas of each flight
# (flight 2 uses the flight 4 CS sigma: its own CS is not usable). Flight 5
# climbs to about 360 m at 600-860 s.
"$REPO/.venv/bin/python" "$REPO/programs/scripts/plot_bledar_plus_dop.py" \
  "$ROOT/data" "$ROOT/paper" 2:1043:1193:1700:0.93:0.92:1.27,4:236:286:1160:2.91:1.30:1.27,5:107.19:157.19:1300:2.55:1.05:1.30 |
  tee -a "$ROOT/results/summary.txt"

# Paper figures and RMSE table against the RTK reference (MATLAB).
(cd "$REPO/programs/scripts" && ROOT="$ROOT" "$MATLAB" -batch plot_bledar_plus_paper) |
  tee -a "$ROOT/results/summary.txt"
