#!/usr/bin/env python3
"""Covariance consistency of the short MEMS flight (run_mems_short.sh).

Reads the manifest (lag, init, pose, bias, run, csv). The result CSVs must
have the --full-cov columns (full 3x3 attitude covariance in Euler angles,
velocity and position covariance in NED). For each (initial attitude sigma,
lag, filter) and time window, over all Monte Carlo runs:

  NEES  : mean of e^T C^-1 e with the full 3x3 block (expected 3)
  dNEES : mean of sum_i e_i^2 / C_ii, diagonal only (expected 3)
  in3s  : percentage of error components inside +/-3 sigma (expected 99.7)

The 95 % band for the mean NEES of R runs at one time is chi2(3R)/R; a
window average has a narrower band, but its samples are correlated in time.
Also: RMS yaw error and RMS yaw sigma, and figures (NEES and yaw over time).

Usage: mems_covariance_analysis.py <manifest.tsv> --out-dir DIR
"""
import argparse
import os
from collections import OrderedDict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import chi2  # noqa: E402

BLOCKS = OrderedDict([
    ("Att", ["att_err_roll", "att_err_pitch", "att_err_yaw"]),
    ("Vel", ["vel_err_n", "vel_err_e", "vel_err_d"]),
    ("Pos", ["pos_err_n", "pos_err_e", "pos_err_d"]),
])
UPPER = ["00", "01", "02", "11", "12", "22"]
WINDOWS = [(0, 60), (60, 120), (120, 300), (300, 1800)]
STYLE = {("SE3", "cb"): ("tab:blue", "-"), ("SE23", "cb"): ("tab:blue", ":"),
         ("SE3", "gm"): ("tab:red", "-"), ("SE23", "gm"): ("tab:red", ":")}
LABEL = {"SE3": "SE(3)", "SE23": r"SE$_2$(3)"}


def load_block(df, blk):
    """Errors (n x 3) and full covariances (n x 3 x 3) of one block."""
    e = df[BLOCKS[blk]].to_numpy()
    u = df[[f"cov_{blk.lower()}_{c}" for c in UPPER]].to_numpy()
    C = np.empty((len(df), 3, 3))
    C[:, 0, 0], C[:, 0, 1], C[:, 0, 2] = u[:, 0], u[:, 1], u[:, 2]
    C[:, 1, 1], C[:, 1, 2], C[:, 2, 2] = u[:, 3], u[:, 4], u[:, 5]
    C[:, 1, 0], C[:, 2, 0], C[:, 2, 1] = u[:, 1], u[:, 2], u[:, 4]
    return e, C


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    fig_dir = os.path.join(args.out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    m = pd.read_csv(args.manifest, sep="\t", header=None, dtype=str,
                    names=["lag", "init", "pose", "bias", "run", "csv"])
    lags = sorted(m.lag.unique(), key=float)
    rows = []
    series = {}  # (init, lag, pose, bias) -> dict of time series
    for (init, lag, pose, bias), g in m.groupby(["init", "lag", "pose", "bias"]):
        dfs = [pd.read_csv(c) for c in g.csv]
        t = dfs[0]["t"].to_numpy()
        R = len(dfs)
        ser = {"t": t}
        for blk in BLOCKS:
            nees = np.zeros((R, len(t)))
            dnees = np.zeros((R, len(t)))
            ins = np.zeros((R, len(t)))
            for r, d in enumerate(dfs):
                e, C = load_block(d, blk)
                ok = np.all(np.diagonal(C, axis1=1, axis2=2) > 0, axis=1)
                nees[r] = np.nan
                dnees[r] = np.nan
                ins[r] = np.nan
                nees[r, ok] = np.einsum("ni,ni->n", e[ok],
                                        np.linalg.solve(C[ok], e[ok][..., None])[..., 0])
                dg = np.diagonal(C[ok], axis1=1, axis2=2)
                dnees[r, ok] = (e[ok] ** 2 / dg).sum(1)
                ins[r, ok] = (np.abs(e[ok]) <= 3 * np.sqrt(dg)).mean(1) * 100
            ser[blk] = np.nanmean(nees, 0)
            for a, b in WINDOWS:
                w = (t >= a) & (t < b)
                rows.append(dict(init=init, lag=float(lag), pose=pose, bias=bias,
                                 block=blk, window=f"{a}-{b}",
                                 NEES=np.nanmean(nees[:, w]),
                                 dNEES=np.nanmean(dnees[:, w]),
                                 in3s=np.nanmean(ins[:, w])))
        yaw = np.stack([np.degrees(d["att_err_yaw"].to_numpy()) for d in dfs])
        syaw = np.stack([np.degrees(np.sqrt(d["cov_att_22"].to_numpy())) for d in dfs])
        ser["yaw_rms"] = np.sqrt((yaw ** 2).mean(0))
        ser["yaw_sig"] = np.sqrt((syaw ** 2).mean(0))
        ser["R"] = R
        for a, b in WINDOWS:
            w = (t >= a) & (t < b)
            rows.append(dict(init=init, lag=float(lag), pose=pose, bias=bias,
                             block="yaw", window=f"{a}-{b}",
                             NEES=np.sqrt((yaw[:, w] ** 2).mean()),
                             dNEES=np.sqrt((syaw[:, w] ** 2).mean()), in3s=np.nan))
        series[(init, lag, pose, bias)] = ser

    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(args.out_dir, "covariance_summary.tsv"), sep="\t",
               index=False)
    R = next(iter(series.values()))["R"]
    lo, hi = chi2.ppf([0.025, 0.975], 3 * R) / R
    print(f"Mean NEES over {R} runs (expected 3; 95 % band at one time "
          f"[{lo:.2f}, {hi:.2f}]); full = with off-diagonal terms.")
    for init in sorted(res.init.unique()):
        for blk in list(BLOCKS) + ["yaw"]:
            print(f"\n## initial attitude sigma {init} deg, {blk}"
                  + ("  (RMS yaw error / RMS yaw sigma [deg])" if blk == "yaw" else
                     "  (full NEES | diagonal NEES | % inside 3 sigma)"))
            sub = res[(res.init == init) & (res.block == blk)]
            print(f"{'lag':>4s} {'filter':10s}" +
                  "".join(f"{w:>24s}" for w in [f'{a}-{b} s' for a, b in WINDOWS]))
            for lag in lags:
                for pose in ("SE3", "SE23"):
                    for bias in ("cb", "gm"):
                        s = sub[(sub.lag == float(lag)) & (sub.pose == pose) &
                                (sub.bias == bias)]
                        cells = []
                        for a, b in WINDOWS:
                            x = s[s.window == f"{a}-{b}"].iloc[0]
                            cells.append(f"{x.NEES:7.2f} /{x.dNEES:6.2f}" if blk == "yaw"
                                         else f"{x.NEES:6.2f}|{x.dNEES:6.2f}|{x.in3s:5.1f}")
                        print(f"{lag:>4s} {pose + '+' + bias.upper():10s}" +
                              "".join(f"{c:>24s}" for c in cells))

    # Figures: for each initial sigma, NEES over time (rows = blocks, columns
    # = lags) and yaw RMS error / sigma over time (columns = lags).
    for init in sorted({k[0] for k in series}):
        fig, axes = plt.subplots(3, len(lags), figsize=(5 * len(lags), 10),
                                 sharex=True, squeeze=False)
        for j, lag in enumerate(lags):
            for i, blk in enumerate(BLOCKS):
                ax = axes[i, j]
                ax.axhspan(lo, hi, color="0.85", lw=0, label="95 % band")
                ax.axhline(3, color="k", lw=0.6)
                for (pose, bias), (col, ls) in STYLE.items():
                    s = series.get((init, lag, pose, bias))
                    if s is not None:
                        ax.plot(s["t"], s[blk], color=col, ls=ls, lw=1.0,
                                label=f"{LABEL[pose]}+{bias.upper()}")
                ax.set_yscale("log")
                ax.set_title(f"{blk} NEES, lag {lag} s", fontsize=9)
                ax.grid(True, lw=0.3, which="both")
        for ax in axes[-1]:
            ax.set_xlabel("t [s]")
        h, l = axes[0, 0].get_legend_handles_labels()
        fig.legend(h, l, loc="upper center", ncol=5)
        fig.suptitle(f"MEMS flight, initial attitude sigma {init} deg: "
                     f"mean full NEES over {R} runs", y=0.995)
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        base = os.path.join(fig_dir, f"mems_nees_att{init.replace(',', '_')}")
        for ext in ("png", "pdf"):
            fig.savefig(f"{base}.{ext}", dpi=130 if ext == "png" else None)
        plt.close(fig)

        fig, axes = plt.subplots(1, len(lags), figsize=(5 * len(lags), 4),
                                 squeeze=False)
        for j, lag in enumerate(lags):
            ax = axes[0, j]
            for (pose, bias), (col, ls) in STYLE.items():
                s = series.get((init, lag, pose, bias))
                if s is not None:
                    name = f"{LABEL[pose]}+{bias.upper()}"
                    ax.plot(s["t"], s["yaw_rms"], color=col, ls=ls, lw=1.6,
                            label=f"{name} RMS yaw error")
                    ax.plot(s["t"], s["yaw_sig"], color=col, ls=ls, lw=0.7,
                            label=f"{name} RMS yaw $\\sigma$")
            ax.set_yscale("log")
            ax.set_xlim(0, 300)
            ax.set_title(f"Yaw, lag {lag} s (first 300 s)", fontsize=9)
            ax.set_xlabel("t [s]")
            ax.grid(True, lw=0.3, which="both")
        axes[0, 0].set_ylabel("[deg]")
        h, l = axes[0, 0].get_legend_handles_labels()
        fig.legend(h, l, loc="upper center", ncol=4, fontsize=8)
        fig.tight_layout(rect=(0, 0, 1, 0.82))
        base = os.path.join(fig_dir, f"mems_yaw_att{init.replace(',', '_')}")
        for ext in ("png", "pdf"):
            fig.savefig(f"{base}.{ext}", dpi=130 if ext == "png" else None)
        plt.close(fig)
    print(f"\nTable: {os.path.join(args.out_dir, 'covariance_summary.tsv')}; "
          f"figures: {fig_dir}")


if __name__ == "__main__":
    main()
