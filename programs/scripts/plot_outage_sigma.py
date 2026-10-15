#!/usr/bin/env python3
"""Monte Carlo error and 3-sigma plots for each GNSS outage.

For each manifest (run, pose, bias, method, csv) written by
run_longrange_matrix.sh, and for each outage, one 3x3 figure (position N/E/D,
velocity N/E/D, attitude roll/pitch/yaw) over the outage +/- a margin. Each
panel shows, for the four filters (SE3/SE23 x CB/GM), at each keyframe:

  thick line : RMS of the estimation error over all Monte Carlo runs
  thin line  : RMS of the 3-sigma bound over all runs

For a consistent filter the RMS error is about 1/3 of the 3-sigma curve.
Colour = bias model (CB blue, GM red); line style = pose (SE3 solid, SE23
dotted). The 3-sigma columns must be in NED / Euler angles (result CSVs
made after the CovarianceFrames fix).

Output: <out-dir>/longrange_outage<k>_<len>s_<tag>.{pdf,png}

Usage: plot_outage_sigma.py <manifest.tsv> --tag TAG --out-dir DIR [--margin S]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")  # save only, never display
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

BLOCKS = [  # (row label, error columns, 3-sigma columns, axis labels, scale)
    ("Position [m]", ["pos_err_n", "pos_err_e", "pos_err_d"],
     ["sig3_pos_n", "sig3_pos_e", "sig3_pos_d"], ["N", "E", "D"], 1.0),
    ("Velocity [m/s]", ["vel_err_n", "vel_err_e", "vel_err_d"],
     ["sig3_vel_n", "sig3_vel_e", "sig3_vel_d"], ["N", "E", "D"], 1.0),
    ("Attitude [deg]", ["att_err_roll", "att_err_pitch", "att_err_yaw"],
     ["sig3_roll", "sig3_pitch", "sig3_yaw"], ["roll", "pitch", "yaw"],
     180.0 / np.pi),
]
STYLE = {("SE3", "cb"): ("tab:blue", "-"), ("SE23", "cb"): ("tab:blue", ":"),
         ("SE3", "gm"): ("tab:red", "-"), ("SE23", "gm"): ("tab:red", ":")}
LABEL = {"SE3": "SE(3)", "SE23": r"SE$_2$(3)"}
CASE_TEXT = {"fog": "FOG IMU", "rlg": "RLG IMU", "nom": "nominal profile",
             "obs": "observable profile",
             "single": "one IMU factor per outage"}


def outage_spans(t, gnss):
    """(start time, end time) of each outage: first and last keyframe with
    gnss == 0."""
    out = np.r_[0, (gnss == 0).astype(int), 0]
    edges = np.flatnonzero(np.diff(out))
    return [(t[i0], t[i1 - 1]) for i0, i1 in zip(edges[::2], edges[1::2])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("--tag", required=True, help="case tag, e.g. fog_nom_single")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--margin", type=float, default=30.0,
                    help="seconds before and after each outage (default 30)")
    args = ap.parse_args()

    rows = [l.rstrip("\n").split("\t") for l in open(args.manifest) if l.strip()]
    runs = {}  # (pose, bias) -> list of dataframes
    for _run, pose, bias, _method, csv in rows:
        if (pose, bias) in STYLE:
            runs.setdefault((pose, bias), []).append(pd.read_csv(csv))
    ref = next(iter(runs.values()))[0]
    t = ref["t"].to_numpy()
    spans = outage_spans(t, ref["gnss"].to_numpy())
    n_runs = max(len(v) for v in runs.values())
    case = ", ".join(CASE_TEXT.get(p, p) for p in args.tag.split("_"))
    os.makedirs(args.out_dir, exist_ok=True)

    for k, (t0, t1) in enumerate(spans, start=1):
        win = (t >= t0 - args.margin) & (t <= t1 + args.margin)
        tr = t[win] - t0
        dur = round(t1 - t0 + 1)
        fig, axes = plt.subplots(3, 3, figsize=(14, 10), sharex=True)
        for bi, (row, ec, sc, axl, scale) in enumerate(BLOCKS):
            for ai in range(3):
                ax = axes[bi, ai]
                ax.axvspan(0, t1 - t0, color="0.25", alpha=0.5, lw=0, zorder=0,
                           label="GNSS outage" if bi == ai == 0 else None)
                for (pose, bias), dfs in runs.items():
                    col, ls = STYLE[(pose, bias)]
                    e = np.stack([d[ec[ai]].to_numpy()[win] for d in dfs])
                    s = np.stack([d[sc[ai]].to_numpy()[win] for d in dfs])
                    name = f"{LABEL[pose]}+{bias.upper()}"
                    ax.plot(tr, scale * np.sqrt((e ** 2).mean(0)), color=col,
                            ls=ls, lw=1.8,
                            label=f"{name} RMS error" if bi == ai == 0 else None)
                    ax.plot(tr, scale * np.sqrt((s ** 2).mean(0)), color=col,
                            ls=ls, lw=0.8,
                            label=f"{name} RMS 3$\\sigma$" if bi == ai == 0 else None)
                ax.set_ylim(bottom=0)
                ax.set_title(f"{row.split(' ')[0]} {axl[ai]}", fontsize=9)
                ax.grid(True, lw=0.3)
                if ai == 0:
                    ax.set_ylabel(row)
        for ax in axes[-1]:
            ax.set_xlabel("Time from outage start [s]")
        fig.suptitle(f"Long-range flight ({case}): outage {k} ({dur} s), "
                     f"RMS over {n_runs} Monte Carlo runs", y=0.995)
        fig.tight_layout(rect=(0, 0, 1, 0.92))
        h, l = axes[0, 0].get_legend_handles_labels()
        fig.legend(h, l, loc="upper center", ncol=5, fontsize=9,
                   bbox_to_anchor=(0.5, 0.965))
        base = os.path.join(args.out_dir,
                            f"longrange_outage{k}_{dur}s_{args.tag}")
        for ext in ("pdf", "png"):
            fig.savefig(f"{base}.{ext}", dpi=150 if ext == "png" else None)
        plt.close(fig)
        print(f"saved {base}.{{pdf,png}}")


if __name__ == "__main__":
    main()
