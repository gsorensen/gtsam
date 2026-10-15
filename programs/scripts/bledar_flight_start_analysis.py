#!/usr/bin/env python3
"""BLEDAR started in flight with an unknown heading (run_bledar_flight_start.sh).

Reference: the converged run (lag 10 s, SE23, no offset) of
run_bledar_yaw_init.sh, for the yaw and as the internal truth; the position
error is against RTK (in the result CSV). For each lag and Lie group, over all
start times and yaw offsets, by time window after the start:
  - convergence: time after the start until the yaw stays within --conv-deg
    of the reference, and the number of cases not converged in --max-conv s,
  - RMS yaw error vs the reference, RMS yaw sigma and yaw NEES (expected 1),
  - position error vs RTK (RMS) and diagonal position NEES (expected 3).
The reference itself has a yaw sigma of ~2 deg in flight, so the yaw NEES
after convergence is only indicative.

Usage: bledar_flight_start_analysis.py <manifest.tsv> --ref REF.csv --out-dir DIR
"""
import argparse
import os

import numpy as np
import pandas as pd

WINDOWS = [(0, 30), (30, 120), (120, 300)]  # seconds after the start


def wrap(a):
    return np.angle(np.exp(1j * a))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--conv-deg", type=float, default=2.0)
    ap.add_argument("--max-conv", type=float, default=120.0)
    args = ap.parse_args()

    ref = pd.read_csv(args.ref, usecols=["t", "yaw"])
    rt, ry = ref.t.to_numpy(), np.unwrap(ref.yaw.to_numpy())
    m = pd.read_csv(args.manifest, sep="\t", header=None, dtype=str,
                    names=["start", "lag", "off", "pose", "csv"])
    cols = ["t", "yaw", "pos_err_n", "pos_err_e", "pos_err_d", "sig3_yaw",
            "sig3_pos_n", "sig3_pos_e", "sig3_pos_d"]
    rows = []
    for (lag, pose), g in sorted(m.groupby(["lag", "pose"]),
                                 key=lambda x: (float(x[0][0]), x[0][1])):
        conv, late = [], []
        acc = {w: dict(y2=[], s2=[], yn=[], p2=[], pn=[]) for w in WINDOWS}
        for r in g.itertuples():
            T = float(r.start)
            d = pd.read_csv(r.csv, usecols=cols)
            d = d[d.t > T + 0.5]  # rows before the start are placeholders
            t = d.t.to_numpy() - T
            ey = wrap(d.yaw.to_numpy() - np.interp(d.t, rt, ry))
            sy = d.sig3_yaw.to_numpy() / 3
            ep = d[["pos_err_n", "pos_err_e", "pos_err_d"]].to_numpy()
            sp = d[["sig3_pos_n", "sig3_pos_e", "sig3_pos_d"]].to_numpy() / 3
            sp = np.where(sp > 0, sp, np.nan)
            bad = np.flatnonzero(np.abs(np.degrees(ey)) >= args.conv_deg)
            c = t[bad[-1] + 1] if len(bad) and bad[-1] + 1 < len(t) else (
                0.0 if not len(bad) else np.inf)
            conv.append(c)
            if c > args.max_conv:
                late.append(f"T{r.start}/{r.off}deg:{c:.0f}s")
            for w in WINDOWS:
                k = (t >= w[0]) & (t < w[1])
                acc[w]["y2"].append(np.degrees(ey[k]) ** 2)
                acc[w]["s2"].append(np.degrees(sy[k]) ** 2)
                acc[w]["yn"].append((ey[k] / sy[k]) ** 2)
                acc[w]["p2"].append((ep[k] ** 2).sum(1))
                acc[w]["pn"].append(((ep[k] / sp[k]) ** 2).sum(1))
        conv = np.array(conv)
        print(f"lag {lag:>2s} {pose:4s}: yaw within {args.conv_deg:g} deg of the "
              f"reference after: median {np.median(conv):5.1f} s, 90 % "
              f"{np.percentile(conv, 90):6.1f} s, max {np.max(conv):6.1f} s; "
              f"not within {args.max_conv:g} s: {len(late)}/{len(conv)}"
              + (f" ({', '.join(late)})" if late else ""))
        for w in WINDOWS:
            cat = {k: np.concatenate(v) for k, v in acc[w].items()}
            rows.append(dict(lag=lag, pose=pose, window=f"{w[0]}-{w[1]} s",
                             yaw_rms=np.sqrt(np.nanmean(cat["y2"])),
                             yaw_sig=np.sqrt(np.nanmean(cat["s2"])),
                             yaw_nees=np.nanmean(cat["yn"]),
                             pos_rms=np.sqrt(np.nanmean(cat["p2"])),
                             pos_nees=np.nanmean(cat["pn"])))
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(args.out_dir, "summary.tsv"), sep="\t", index=False)
    print("\nBy time window after the start, over all starts and offsets:")
    print(f"{'lag':>4s} {'group':5s} {'window':10s} {'yaw RMS':>9s} {'yaw sig':>8s} "
          f"{'yaw NEES':>9s} {'pos RMS':>8s} {'pos NEES':>9s}")
    for r in res.itertuples():
        print(f"{r.lag:>4s} {r.pose:5s} {r.window:10s} {r.yaw_rms:8.2f}° "
              f"{r.yaw_sig:7.2f}° {r.yaw_nees:9.2f} {r.pos_rms:7.2f}m {r.pos_nees:9.2f}")


if __name__ == "__main__":
    main()
