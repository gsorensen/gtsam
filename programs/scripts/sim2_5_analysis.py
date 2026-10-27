#!/usr/bin/env python3
"""Sim 2.5: SE_2(3) process-noise methods in the long GNSS outages.

Reads the manifest (run, pose, bias, method, csv) of run_sim2_5.sh. The
result CSVs must have the --full-cov columns. For each (method, bias), over
all Monte Carlo runs, and for each outage (gnss == 0 segment):

  NEES     : mean NEES (full 3x3 block, expected 3) over the outage
  NEES_end : mean NEES at the last keyframe of the outage

Output: outage_nees.tsv, a console table, and figures/sim2_5_nees.png (mean
NEES over the flight, outages shaded, 95 % band chi2(3R)/R).

Usage: sim2_5_analysis.py <manifest.tsv> --out-dir DIR
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import chi2  # noqa: E402

from sim1_5_analysis import COLOUR, LABEL, LINE, METHODS, nees_runs  # noqa: E402
from mems_covariance_analysis import BLOCKS  # noqa: E402


def outages(gnss):
    """(start, end) index pairs of the gnss == 0 segments (end inclusive)."""
    out = np.r_[False, gnss == 0, False].astype(int)
    d = np.diff(out)
    return list(zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    fig_dir = os.path.join(args.out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    m = pd.read_csv(args.manifest, sep="\t", header=None, dtype=str,
                    names=["run", "pose", "bias", "method", "csv"])
    rows, series, segs = [], {}, None
    for (method, bias), g in m.groupby(["method", "bias"]):
        dfs = [pd.read_csv(c) for c in g.csv]
        t = dfs[0]["t"].to_numpy()
        segs = outages(dfs[0]["gnss"].to_numpy())
        ser = {"t": t, "R": len(dfs)}
        for blk in BLOCKS:
            nees = nees_runs(dfs, blk)[0]
            ser[blk] = np.nanmean(nees, 0)
            for k, (i0, i1) in enumerate(segs):
                rows.append(dict(method=method, bias=bias, block=blk,
                                 outage=k + 1, dur=t[i1] - t[i0 - 1],
                                 NEES=np.nanmean(nees[:, i0:i1 + 1]),
                                 NEES_end=np.nanmean(nees[:, i1])))
        series[(method, bias)] = ser
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(args.out_dir, "outage_nees.tsv"), sep="\t",
               index=False, float_format="%.6g")

    n_out = len(segs)
    for blk in BLOCKS:
        print(f"\n# {blk} NEES in the outages (expected 3): mean / at the end")
        durs = res[res.block == blk].drop_duplicates("outage").dur.to_numpy()
        print(f"{'method':10s} {'bias':4s}" +
              "".join(f"{f'O{k + 1} ({d:.0f} s)':>18s}" for k, d in enumerate(durs)))
        for method in METHODS:
            for bias in ("cb", "gm"):
                s = res[(res.method == method) & (res.bias == bias) &
                        (res.block == blk)].sort_values("outage")
                if s.empty:
                    continue
                print(f"{LABEL[method]:10s} {bias.upper():4s}" +
                      "".join(f"{a:9.3f}/{b:<8.3f}" for a, b in
                              zip(s.NEES, s.NEES_end)))

    fig, axs = plt.subplots(len(BLOCKS), 1, figsize=(10, 8), sharex=True)
    for ax, blk in zip(axs, BLOCKS):
        R = None
        for method in METHODS:
            for bias in ("cb", "gm"):
                s = series.get((method, bias))
                if s is None:
                    continue
                R = s["R"]
                ax.semilogy(s["t"], s[blk], color=COLOUR[method], ls=LINE[bias],
                            lw=1, label=f"{LABEL[method]}+{bias.upper()}")
        t = next(iter(series.values()))["t"]
        for i0, i1 in segs:
            ax.axvspan(t[i0 - 1], t[i1], color="tab:red", alpha=0.08, zorder=0)
        if R:
            lo, hi = chi2.ppf([0.025, 0.975], 3 * R) / R
            ax.axhspan(lo, hi, color="0.85", zorder=0)
        ax.set_title(f"{blk} NEES")
        ax.grid(True, which="both", alpha=0.3)
    axs[-1].set_xlabel("t [s]")
    axs[0].legend(fontsize=7, ncol=3)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "sim2_5_nees.png"), dpi=150)
    print(f"\n{n_out} outages; figure {fig_dir}/sim2_5_nees.png")


if __name__ == "__main__":
    main()
