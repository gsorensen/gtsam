#!/usr/bin/env python3
"""Unknown-initial-heading test on the BLEDAR flight (run_bledar_yaw_init.sh).

Reference attitude: the DUNE autopilot (aiding_proper/dune_state.csv,
export_dune_state.m, DUNE time corrected to the SentiBoard time). Its yaw has an offset to the true heading; it is
estimated as the circular mean of (DUNE yaw - estimated yaw) over the flight
(--offset-window) of the run with no yaw offset, lag 5 s, SE23, and then
removed. DUNE itself has yaw errors of a few degrees (up to ~7 deg, with
spikes), and its roll/pitch differ from ours by ~1 deg (accuracy and
mounting), so only the yaw is compared with DUNE, and the yaw NEES near
convergence is an upper bound.

For each lag and Lie group, over all initial yaw offsets, by time window:
  - yaw error vs DUNE (RMS), RMS yaw sigma and yaw NEES (1 dof, expected 1),
  - position error vs RTK (RMS) and diagonal position NEES (expected 3),
  - convergence: time after which the yaw is within --conv-deg of the
    internal reference (the run with lag 10 s, SE23 and no yaw offset) for
    good. DUNE is not used for this, because of its own yaw errors.

Usage: bledar_yaw_init_analysis.py <manifest.tsv> --out-dir DIR
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REF = "/Users/ghms/ws/ntnu/parnav/ieee_fusion_cs_df_data/aiding_proper/dune_state.csv"
WINDOWS = [(10, 240), (240, 300), (300, 400), (400, 1370)]  # from 10 s: before
# the first update (~6 s), run_bledar logs a sigma without the prior
WNAME = ["ground", "take-off", "early flight", "flight"]


def wrap(a):
    return np.angle(np.exp(1j * a))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--ref", default=REF)
    ap.add_argument("--conv-deg", type=float, default=2.0)
    ap.add_argument("--offset-window", default="300,1370")
    args = ap.parse_args()
    os.makedirs(os.path.join(args.out_dir, "figures"), exist_ok=True)

    ref = pd.read_csv(args.ref)
    rt = ref.time.to_numpy()
    rr, rp = ref.roll.to_numpy(), ref.pitch.to_numpy()
    ry = np.unwrap(ref.yaw.to_numpy())
    m = pd.read_csv(args.manifest, sep="\t", header=None, dtype=str,
                    names=["lag", "off", "pose", "csv"])
    cols = ["t", "roll", "pitch", "yaw", "pos_err_n", "pos_err_e", "pos_err_d",
            "sig3_roll", "sig3_pitch", "sig3_yaw", "sig3_pos_n", "sig3_pos_e",
            "sig3_pos_d"]
    data = {(r.lag, r.off, r.pose): pd.read_csv(r.csv, usecols=cols)
            for r in m.itertuples()}

    # Constant DUNE yaw offset from the reference run.
    a, b = map(float, args.offset_window.split(","))
    d0 = data[("5", "0", "SE23")]
    w = (d0.t >= a) & (d0.t <= b)
    dy = wrap(np.interp(d0.t[w], rt, ry) - d0.yaw[w])
    yaw_off = np.angle(np.mean(np.exp(1j * dy)))
    print(f"DUNE yaw offset {np.degrees(yaw_off):+.2f} deg (residual RMS "
          f"{np.degrees(np.sqrt(np.mean(wrap(dy - yaw_off) ** 2))):.2f} deg)")

    def errors(d):
        t = d.t.to_numpy()
        ok = (t >= rt[0]) & (t <= rt[-1])
        e = np.full((len(t), 3), np.nan)
        e[ok, 0] = wrap(d.roll.to_numpy()[ok] - np.interp(t[ok], rt, rr))
        e[ok, 1] = wrap(d.pitch.to_numpy()[ok] - np.interp(t[ok], rt, rp))
        e[ok, 2] = wrap(d.yaw.to_numpy()[ok] - (np.interp(t[ok], rt, ry) - yaw_off))
        return t, e

    lags = sorted(m.lag.unique(), key=float)
    own = data[(lags[-1], "0", "SE23")]
    own_t, own_y = own.t.to_numpy(), np.unwrap(own.yaw.to_numpy())
    rows = []
    curves = {}
    for lag in lags:
        for pose in ("SE3", "SE23"):
            att_n, pos_n, yaw2, ysig2, pos2, conv, notconv = ([] for _ in range(7))
            yawc = []
            for off in m[(m.lag == lag) & (m.pose == pose)].off:
                d = data[(lag, off, pose)]
                t, e = errors(d)
                sa = d[["sig3_roll", "sig3_pitch", "sig3_yaw"]].to_numpy() / 3
                sp = d[["sig3_pos_n", "sig3_pos_e", "sig3_pos_d"]].to_numpy() / 3
                ep = d[["pos_err_n", "pos_err_e", "pos_err_d"]].to_numpy()
                sa = np.where(sa > 0, sa, np.nan)
                sp = np.where(sp > 0, sp, np.nan)
                att_n.append((e[:, 2] / sa[:, 2]) ** 2)
                pos_n.append(((ep / sp) ** 2).sum(1))
                yaw2.append(np.degrees(e[:, 2]) ** 2)
                ysig2.append(np.degrees(sa[:, 2]) ** 2)
                pos2.append((ep ** 2).sum(1))
                ey = np.degrees(wrap(d.yaw.to_numpy() - np.interp(t, own_t, own_y)))
                bad = np.flatnonzero(~(np.abs(ey) < args.conv_deg))
                conv.append(t[bad[-1] + 1] if len(bad) and bad[-1] + 1 < len(t) else 0.0)
                yawc.append(np.abs(np.degrees(e[:, 2])))
            curves[(lag, pose)] = (t, np.sqrt(np.nanmean(np.stack(yaw2), 0)),
                                   np.sqrt(np.nanmean(np.stack(ysig2), 0)))
            for (wa, wb), wn in zip(WINDOWS, WNAME):
                win = (t >= wa) & (t < wb)
                rows.append(dict(
                    lag=lag, pose=pose, window=wn,
                    yaw_rms=np.sqrt(np.nanmean(np.stack(yaw2)[:, win])),
                    yaw_sig=np.sqrt(np.nanmean(np.stack(ysig2)[:, win])),
                    yaw_nees=np.nanmean(np.stack(att_n)[:, win]),
                    pos_rms=np.sqrt(np.nanmean(np.stack(pos2)[:, win])),
                    pos_nees=np.nanmean(np.stack(pos_n)[:, win])))
            offs = list(m[(m.lag == lag) & (m.pose == pose)].off)
            slow = [f"{o}:{c:.0f}s" for o, c in zip(offs, conv) if c > np.median(conv) + 20]
            print(f"lag {lag:>2s} {pose:4s}: yaw within {args.conv_deg:g} deg of the "
                  f"internal reference for good from: median {np.median(conv):6.0f} s, "
                  f"max {np.max(conv):6.0f} s; slow offsets: {', '.join(slow) or '-'}")

    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(args.out_dir, "summary.tsv"), sep="\t", index=False)
    print("\nBy time window, over all offsets (yaw vs DUNE, NEES expected 1; "
          "position vs RTK, diagonal NEES expected 3):")
    print(f"{'lag':>4s} {'group':5s} {'window':13s} {'yaw RMS':>9s} {'yaw sig':>8s} "
          f"{'yaw NEES':>9s} {'pos RMS':>8s} {'pos NEES':>9s}")
    for r in res.itertuples():
        print(f"{r.lag:>4s} {r.pose:5s} {r.window:13s} {r.yaw_rms:8.2f}° "
              f"{r.yaw_sig:7.2f}° {r.yaw_nees:9.2f} {r.pos_rms:7.2f}m "
              f"{r.pos_nees:9.2f}")

    fig, axes = plt.subplots(1, len(lags), figsize=(5 * len(lags), 4), squeeze=False)
    for j, lag in enumerate(lags):
        ax = axes[0, j]
        for pose, ls in (("SE3", "-"), ("SE23", ":")):
            t, er, sg = curves[(lag, pose)]
            ax.plot(t, er, "k" + ls, lw=1.5,
                    label=f"{'SE(3)' if pose == 'SE3' else 'SE$_2$(3)'} RMS yaw error")
            ax.plot(t, sg, "C1" + ls, lw=0.8,
                    label=f"{'SE(3)' if pose == 'SE3' else 'SE$_2$(3)'} RMS yaw $\\sigma$")
        ax.set_yscale("log")
        ax.set_xlim(200, 500)
        ax.set_title(f"lag {lag} s", fontsize=9)
        ax.set_xlabel("t [s]")
        ax.grid(True, lw=0.3, which="both")
    axes[0, 0].set_ylabel("[deg]")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=4, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.85))
    base = os.path.join(args.out_dir, "figures", "bledar_yaw_init")
    for ext in ("png", "pdf"):
        fig.savefig(f"{base}.{ext}", dpi=130 if ext == "png" else None)
    print(f"\nFigure: {base}.png")


if __name__ == "__main__":
    main()
