#!/usr/bin/env python3
"""Sim 1.5: SE_2(3) process-noise methods (run_sim1_5.sh).

Reads the manifest (lag, method, bias, run, csv). For each (lag, method,
bias), over all Monte Carlo runs:

  covariance_summary.tsv : mean NEES (full 3x3 block, expected 3), diagonal
                           NEES and % inside +/-3 sigma, per block and window
  rmse_summary.tsv       : state RMSE per phase (full flight and --phases)
  figures/sim1_5_nees.png: mean NEES over time (Att, Vel, Pos x lags), with
                           the 95 % band chi2(3R)/R for the mean of R runs

The NEES and RMSE definitions are those of mems_covariance_analysis.py.

Usage: sim1_5_analysis.py <manifest.tsv> --out-dir DIR
           [--windows a-b,c-d,...] [--phases name:a-b,...]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import chi2  # noqa: E402

from mems_covariance_analysis import BLOCKS, RMSE_BLOCKS, load_block  # noqa: E402

METHODS = ["brossard", "ours", "vanloan"]
LABEL = {"brossard": "Brossard", "ours": "Ours", "vanloan": "Van Loan"}
COLOUR = {"brossard": "tab:green", "ours": "tab:blue", "vanloan": "tab:orange"}
LINE = {"cb": "-", "gm": "--"}


def nees_runs(dfs, blk):
    """NEES, diagonal NEES and % inside 3 sigma (runs x time) of one block."""
    R, n = len(dfs), len(dfs[0])
    nees, dnees, ins = (np.full((R, n), np.nan) for _ in range(3))
    for r, d in enumerate(dfs):
        e, C = load_block(d, blk)
        ok = np.all(np.diagonal(C, axis1=1, axis2=2) > 0, axis=1)
        nees[r, ok] = np.einsum("ni,ni->n", e[ok],
                                np.linalg.solve(C[ok], e[ok][..., None])[..., 0])
        dg = np.diagonal(C[ok], axis1=1, axis2=2)
        dnees[r, ok] = (e[ok] ** 2 / dg).sum(1)
        ins[r, ok] = (np.abs(e[ok]) <= 3 * np.sqrt(dg)).mean(1) * 100
    return nees, dnees, ins


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--windows", default="0-20,20-80,80-300,300-600")
    ap.add_argument("--phases", default=None)
    args = ap.parse_args()
    windows = [tuple(int(x) for x in w.split("-")) for w in args.windows.split(",")]
    phases = [("full", -np.inf, np.inf)]
    if args.phases:
        for p in args.phases.split(","):
            name, w = p.split(":")
            a, b = (float(x) for x in w.split("-"))
            phases.append((name, a, b))
    fig_dir = os.path.join(args.out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    m = pd.read_csv(args.manifest, sep="\t", header=None, dtype=str,
                    names=["lag", "method", "bias", "run", "csv"])
    lags = sorted(m.lag.unique(), key=float)
    rows, rmse_rows, series = [], [], {}
    for (lag, method, bias), g in m.groupby(["lag", "method", "bias"]):
        dfs = [pd.read_csv(c) for c in g.csv]
        t = dfs[0]["t"].to_numpy()
        R = len(dfs)
        for name, a, b in phases:
            w = (t >= a) & (t < b)
            rr = dict(lag=float(lag), method=method, bias=bias, runs=R, phase=name)
            for blk, (cols, scale) in RMSE_BLOCKS.items():
                rr[blk] = scale * np.sqrt(np.mean(
                    [(d[cols].to_numpy()[w] ** 2).sum(1).mean() for d in dfs]))
            rmse_rows.append(rr)
        ser = {"t": t, "R": R}
        for blk in BLOCKS:
            nees, dnees, ins = nees_runs(dfs, blk)
            ser[blk] = np.nanmean(nees, 0)
            for a, b in windows:
                w = (t >= a) & (t < b)
                rows.append(dict(lag=float(lag), method=method, bias=bias,
                                 block=blk, window=f"{a}-{b}",
                                 NEES=np.nanmean(nees[:, w]),
                                 dNEES=np.nanmean(dnees[:, w]),
                                 in3s=np.nanmean(ins[:, w])))
        series[(lag, method, bias)] = ser

    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(args.out_dir, "covariance_summary.tsv"), sep="\t",
               index=False, float_format="%.6g")
    rmse = pd.DataFrame(rmse_rows)
    rmse.to_csv(os.path.join(args.out_dir, "rmse_summary.tsv"), sep="\t",
                index=False, float_format="%.6g")

    # Console tables.
    for blk in BLOCKS:
        print(f"\n# Mean {blk} NEES (expected 3) per window [s]")
        print(f"{'lag':>4s} {'method':10s} {'bias':4s}" +
              "".join(f"{a}-{b:<6d}".rjust(10) for a, b in windows))
        for lag in lags:
            for method in METHODS:
                for bias in ("cb", "gm"):
                    s = res[(res.lag == float(lag)) & (res.method == method) &
                            (res.bias == bias) & (res.block == blk)]
                    if s.empty:
                        continue
                    print(f"{lag:>4s} {LABEL[method]:10s} {bias.upper():4s}" +
                          "".join(f"{v:10.2f}" for v in s.NEES))
    for name, _, _ in phases:
        print(f"\n# State RMSE, phase {name} (Att deg, Vel m/s, Pos m, "
              "AccB mg, GyrB deg/h)")
        print(f"{'lag':>4s} {'method':10s} {'bias':4s}" +
              "".join(f"{k:>9s}" for k in RMSE_BLOCKS))
        for lag in lags:
            for method in METHODS:
                for bias in ("cb", "gm"):
                    s = rmse[(rmse.lag == float(lag)) & (rmse.method == method) &
                             (rmse.bias == bias) & (rmse.phase == name)]
                    if s.empty:
                        continue
                    print(f"{lag:>4s} {LABEL[method]:10s} {bias.upper():4s}" +
                          "".join(f"{s[k].iloc[0]:9.3f}" for k in RMSE_BLOCKS))

    # NEES over time.
    fig, axs = plt.subplots(len(BLOCKS), len(lags), figsize=(5 * len(lags), 8),
                            sharex=True, squeeze=False)
    for j, lag in enumerate(lags):
        for i, blk in enumerate(BLOCKS):
            ax = axs[i, j]
            R = None
            for method in METHODS:
                for bias in ("cb", "gm"):
                    s = series.get((lag, method, bias))
                    if s is None:
                        continue
                    R = s["R"]
                    ax.semilogy(s["t"], s[blk], color=COLOUR[method],
                                ls=LINE[bias], lw=1,
                                label=f"{LABEL[method]}+{bias.upper()}")
            if R:
                lo, hi = chi2.ppf([0.025, 0.975], 3 * R) / R
                ax.axhspan(lo, hi, color="0.85", zorder=0)
            ax.set_title(f"{blk} NEES, lag {lag} s")
            ax.grid(True, which="both", alpha=0.3)
            if i == len(BLOCKS) - 1:
                ax.set_xlabel("t [s]")
    axs[0, 0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "sim1_5_nees.png"), dpi=150)


if __name__ == "__main__":
    main()
