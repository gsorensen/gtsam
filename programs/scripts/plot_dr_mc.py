"""Plot the DeadReckoningMC output: mean NEES of each block (truth reference)
for Brossard and Ours, and the sigma ratio Brossard / Ours - 1.
Usage: plot_dr_mc.py <dr_mc.tsv> <runs> <output PDF>
"""
import sys

import matplotlib
import pandas as pd
from scipy.stats import chi2

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"],
                     "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
                     "font.size": 8, "axes.grid": True, "grid.alpha": 0.3})
d = pd.read_csv(sys.argv[1], sep="\t")
M = int(sys.argv[2])
lo, hi = chi2.ppf([0.025, 0.975], 3 * M) / M
LINES = [("brossard", "Brossard (simple)", "#cc79a7", "-"),
         ("ours", "Ours", "#0072b2", "--")]
BLK = [("theta", "Att."), ("nu", "Vel."), ("rho", "Pos.")]

fig, ax = plt.subplots(2, 3, figsize=(6.6, 3.6), sharex=True)
for j, (b, bl) in enumerate(BLK):
    a = ax[0, j]
    a.axhspan(lo, hi, color="0.85", lw=0)
    a.axhline(3, color="k", lw=0.6)
    for c, lab, col, ls in LINES:
        s = d[(d.config == c) & (d.ref == "truth")]
        a.plot(s.t, s[f"nees_{b}"], color=col, ls=ls, lw=1, label=lab)
    a.set_ylim(2.6, 3.6)
    a.set_title(f"{bl} NEES (truth ref.)")
    a = ax[1, j]
    bs = d[(d.config == "brossard") & (d.ref == "truth")].set_index("t")
    os_ = d[(d.config == "ours") & (d.ref == "truth")].set_index("t")
    a.plot(bs.index, bs[f"sig_{b}"] / os_[f"sig_{b}"] - 1, color="k", lw=1)
    a.set_title(rf"{bl}: $\sigma_\mathrm{{B}}/\sigma_\mathrm{{Ours}} - 1$")
    a.set_xlabel("Time [s]")
    for a in ax[:, j]:
        a.axvspan(600, 630, color="0.92", lw=0, zorder=0)
h, l = ax[0, 0].get_legend_handles_labels()
fig.legend(h, l, ncol=2, loc="upper center", frameon=False)
fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.94))
fig.savefig(sys.argv[3])
