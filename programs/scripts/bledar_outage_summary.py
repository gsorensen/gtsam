#!/usr/bin/env python3
"""Summary of the BLEDAR outage study (run_bledar_outage.sh).

For each case, outage and filter: the 3-sigma of position, velocity and
attitude just before the outage and at its end, and the position error
against RTK at the end. Prints the table and writes <out>/outage_summary.tsv.

Usage:
  bledar_outage_summary.py <out dir> <len s> <case>... -- <phase:t0>...
"""
import sys

import numpy as np
import pandas as pd

FILTERS = [("SE(3)+CB", "cb"), ("SE(3)+GM", "gm"),
           ("SE2(3)+CB", "cb_se23"), ("SE2(3)+GM", "gm_se23")]
SIG = {"pos": ["sig3_pos_n", "sig3_pos_e", "sig3_pos_d"],
       "vel": ["sig3_vel_n", "sig3_vel_e", "sig3_vel_d"],
       "att": ["sig3_roll", "sig3_pitch", "sig3_yaw"]}


def main():
    out, length = sys.argv[1], float(sys.argv[2])
    sep = sys.argv.index("--")
    cases, outages = sys.argv[3:sep], sys.argv[sep + 1:]
    rows = []
    for case in cases:
        for o in outages:
            phase, t0 = o.split(":")[0], float(o.split(":")[1])
            for label, tag in FILTERS:
                df = pd.read_csv(f"{out}/{case}_{phase}/bledar_{tag}.csv")
                a = df[df.t < t0].iloc[-1]                 # last row before
                b = df[df.t < t0 + length].iloc[-1]        # end of the outage
                r = {"case": case, "phase": phase, "t0": t0, "filter": label}
                for blk, cols in SIG.items():
                    for ax, c in zip("123", cols):
                        r[f"{c}_start"] = a[c]
                        r[f"{c}_end"] = b[c]
                for ax in "ned":
                    r[f"pos_err_{ax}_end"] = b[f"pos_err_{ax}"]
                rows.append(r)
    res = pd.DataFrame(rows)
    res.to_csv(f"{out}/outage_summary.tsv", sep="\t", index=False,
               float_format="%.6g")

    deg = 180.0 / np.pi   # sig3_roll/pitch/yaw are in rad
    print(f"3-sigma at the end of the {length:g} s outage (start in brackets);"
          " position error against RTK at the end")
    print(f"{'case':5s} {'phase':10s} {'filter':10s} "
          f"{'pos N/E/D [m]':>32s} {'vel N/E/D [m/s]':>32s} "
          f"{'att r/p/y [deg]':>32s} {'pos err N/E/D [m]':>22s}")
    for _, r in res.iterrows():
        def blk(cols, s=1.0):
            return " ".join(f"{r[c + '_end'] * s:5.2f}({r[c + '_start'] * s:4.2f})"
                            for c in cols)
        err = " ".join(f"{r[f'pos_err_{a}_end']:+6.2f}" for a in "ned")
        print(f"{r['case']:5s} {r['phase']:10s} {r['filter']:10s} "
              f"{blk(SIG['pos'])} {blk(SIG['vel'])} {blk(SIG['att'], deg)} {err}")
    print(f"Wrote {out}/outage_summary.tsv")


if __name__ == "__main__":
    main()
