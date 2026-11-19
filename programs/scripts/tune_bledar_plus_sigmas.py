#!/usr/bin/env python3
"""Measurement sigma of each aiding source against the RTK position.

The residual of each measurement is z - h(p_rtk), with the RTK position
(carrier fixed, linearly interpolated to the measurement time) and the same
models as the factors of run_bledar_plus:
  DF:  d = R_rn^T (p - t_rn), az = atan2(d_y, d_x), el = atan2(-d_z, |d_xy|)
  CS:  |p - p_Rl| (R5 at the ground station), UWB: |p - p_anchor|
The sigma is the robust standard deviation 1.4826 median|r - median r|, over
[t0, t1] (the aided phase). The antenna lever arm (< 0.35 m) is ignored.

Usage: tune_bledar_plus_sigmas.py <data dir> <t0> <t1>
"""
import sys

import numpy as np
import pandas as pd

ANCHOR_OF_LINK = {1: 4, 2: 3, 3: 5, 4: 2, 5: 1}  # reflector Rl -> UWB anchor


def robust(r):
    r = r[np.isfinite(r)]
    return np.median(r), 1.4826 * np.median(np.abs(r - np.median(r))), len(r)


def main():
    d, t0, t1 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    g = pd.read_csv(f"{d}/gnss.csv")
    g = g[g.carr == 2]
    anchors = pd.read_csv(f"{d}/anchors.csv")[["n", "e", "d"]].to_numpy()
    radio = pd.read_csv(f"{d}/radio.csv").to_numpy()[0]
    t_rn, R_rn = radio[:3], radio[3:].reshape(3, 3)

    def pos(t):
        return np.column_stack([np.interp(t, g.time, g[c], left=np.nan,
                                          right=np.nan) for c in "ned"])

    out = []
    df = pd.read_csv(f"{d}/df.csv")
    df = df[(df.time >= t0) & (df.time <= t1)]
    if len(df):
        v = (pos(df.time.to_numpy()) - t_rn) @ R_rn  # rows: R_rn^T (p - t_rn)
        az = np.arctan2(v[:, 1], v[:, 0])
        el = np.arctan2(-v[:, 2], np.hypot(v[:, 0], v[:, 1]))
        wrap = lambda a: np.angle(np.exp(1j * a))
        out.append(("df_az [deg]",) + robust(np.rad2deg(wrap(df.az - az))))
        out.append(("df_el [deg]",) + robust(np.rad2deg(wrap(df.el - el))))
    for name, file, col, amap in [("cs", "cs.csv", "link", ANCHOR_OF_LINK),
                                  ("uwb", "uwb.csv", "anchor", None)]:
        m = pd.read_csv(f"{d}/{file}")
        m = m[(m.time >= t0) & (m.time <= t1)]
        if not len(m):
            continue
        a = m[col].map(amap) if amap else m[col]
        p = pos(m.time.to_numpy())
        r = m.range - np.linalg.norm(p - anchors[a.to_numpy() - 1], axis=1)
        out.append((f"{name} [m]",) + robust(r.to_numpy()))
        for ch in sorted(m[col].unique()):
            k = (m[col] == ch).to_numpy()
            out.append((f"  {name} {col} {ch} [m]",) + robust(r.to_numpy()[k]))
    print(f"{d}: residuals against RTK over {t0:.0f}..{t1:.0f} s")
    for name, med, sig, n in out:
        print(f"  {name:22s} n={n:6d} median {med:8.3f} robust sigma {sig:7.3f}")


if __name__ == "__main__":
    main()
