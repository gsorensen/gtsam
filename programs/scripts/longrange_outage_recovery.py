#!/usr/bin/env python3
"""Outage and recovery statistics of the long-range study, for each outage.

For each filter (manifest: run, pose, bias, method, csv from
run_longrange_matrix.sh) and each GNSS outage, over all Monte Carlo runs:
  yaw sig : median yaw sigma [deg] at the start and at the end of the outage
  pos end : RMS position error norm [m] at the end of the outage
  att end : RMS attitude error norm [deg] at the end of the outage
  NEES    : mean diagonal NEES of attitude / velocity / position in the
            outage (expected 3 each)
  att +60s: median attitude error norm [deg] 60 s after the GNSS returns,
            and the number of runs with an error above --recovered deg

Usage: longrange_outage_recovery.py <manifest.tsv> [--recovered 5]
"""
import argparse

import numpy as np
import pandas as pd

ATT = ["att_err_roll", "att_err_pitch", "att_err_yaw"]
VEL = ["vel_err_n", "vel_err_e", "vel_err_d"]
POS = ["pos_err_n", "pos_err_e", "pos_err_d"]
S_ATT = ["sig3_roll", "sig3_pitch", "sig3_yaw"]
S_VEL = ["sig3_vel_n", "sig3_vel_e", "sig3_vel_d"]
S_POS = ["sig3_pos_n", "sig3_pos_e", "sig3_pos_d"]


def nees(d, k, err, sig):
    e = d[err].to_numpy()[k]
    s = d[sig].to_numpy()[k] / 3
    s = np.where(s > 0, s, np.nan)
    return ((e / s) ** 2).sum(1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("--recovered", type=float, default=5.0)
    args = ap.parse_args()
    m = pd.read_csv(args.manifest, sep="\t", header=None, dtype=str,
                    names=["run", "pose", "bias", "method", "csv"])
    print(f"{'filter':10s} {'out':>3s} {'yaw sig start->end':>19s} {'pos end':>10s} "
          f"{'att end':>8s} {'NEES att/vel/pos':>20s} {'att +60s':>9s} "
          f"{'not rec.':>8s}")
    for (pose, bias), g in m.groupby(["pose", "bias"], sort=False):
        rows = {}
        for r in g.itertuples():
            d = pd.read_csv(r.csv)
            gn, t = d.gnss.to_numpy(), d.t.to_numpy()
            st = np.flatnonzero((gn[:-1] == 1) & (gn[1:] == 0)) + 1
            en = np.flatnonzero((gn[:-1] == 0) & (gn[1:] == 1))
            sy = np.degrees(d.sig3_yaw.to_numpy() / 3)
            ea = np.degrees(np.linalg.norm(d[ATT].to_numpy(), axis=1))
            ep = np.linalg.norm(d[POS].to_numpy(), axis=1)
            for o, (a, b) in enumerate(zip(st, en)):
                k = np.arange(a, b + 1)
                k60 = min(np.searchsorted(t, t[b] + 60), len(t) - 1)
                rows.setdefault(o, []).append(dict(
                    sy0=sy[a], sy1=sy[b], pe=ep[b], ae=ea[b], a60=ea[k60],
                    na=nees(d, k, ATT, S_ATT), nv=nees(d, k, VEL, S_VEL),
                    np_=nees(d, k, POS, S_POS)))
        for o, rs in rows.items():
            sy0 = np.median([r["sy0"] for r in rs])
            sy1 = np.median([r["sy1"] for r in rs])
            pe = np.sqrt(np.mean([r["pe"] ** 2 for r in rs]))
            ae = np.sqrt(np.mean([r["ae"] ** 2 for r in rs]))
            na = np.nanmean(np.concatenate([r["na"] for r in rs]))
            nv = np.nanmean(np.concatenate([r["nv"] for r in rs]))
            npos = np.nanmean(np.concatenate([r["np_"] for r in rs]))
            a60 = np.median([r["a60"] for r in rs])
            bad = sum(r["a60"] > args.recovered for r in rs)
            print(f"{pose + '+' + bias.upper():10s} {o + 1:3d} {sy0:8.1f} -> {sy1:6.1f} "
                  f"{pe:10.0f} {ae:8.1f} {na:6.1f} /{nv:6.1f} /{npos:6.1f} "
                  f"{a60:9.2f} {bad:4d}/{len(rs)}")


if __name__ == "__main__":
    main()
