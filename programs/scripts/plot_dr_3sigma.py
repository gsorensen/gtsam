"""3-sigma plots of the DeadReckoningMC trace (--trace file).
Writes, in <out dir>:
  dr_3sigma_noisefree.pdf : noise-free dead reckoning, |error| of Brossard and
                            Ours against the predicted 3 sigma (log scale),
  dr_3sigma_noisy_<config>.pdf : noisy runs of one method, error of the traced
                            runs, predicted +-3 sigma, and +-3 x sample std.
  dr_3sigma_run0.pdf, dr_3sigma_run_clean.pdf : one run (noisy run 0, noise-free),
                            error and +-3 sigma of each method.
Usage: plot_dr_3sigma.py <trace.tsv> <out dir>
"""
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"],
                     "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
                     "font.size": 8, "axes.grid": True, "grid.alpha": 0.3})
d = pd.read_csv(sys.argv[1], sep="\t", dtype={"run": str})
OUT = sys.argv[2]
AX = ["roll", "pitch", "yaw", "vn", "ve", "vd", "pn", "pe", "pd"]
LAB = ["Roll [deg]", "Pitch [deg]", "Yaw [deg]", "$v_N$ [m/s]", "$v_E$ [m/s]",
       "$v_D$ [m/s]", "$p_N$ [m]", "$p_E$ [m]", "$p_D$ [m]"]
SCALE = [180 / np.pi] * 3 + [1.0] * 6
CFG = {"brossard": ("Brossard (simple)", "#cc79a7"),
       "ours": ("Ours", "#0072b2")}


def deco(a, i):
    a.axvspan(600, 630, color="0.92", lw=0, zorder=0)
    a.set_title(LAB[i])
    if i >= 6:
        a.set_xlabel("Time [s]")


def save(fig, name):
    fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.93))
    fig.savefig(f"{OUT}/{name}")
    plt.close(fig)


# Noise-free: |error| of both methods and the predicted 3 sigma.
fig, ax = plt.subplots(3, 3, figsize=(6.6, 5.6), sharex=True)
for i, a in enumerate(ax.flat):
    deco(a, i)
    for c, (lab, col) in CFG.items():
        s = d[(d.run == "clean") & (d.config == c)]
        a.semilogy(s.t, np.abs(s[f"e_{AX[i]}"]) * SCALE[i] + 1e-12, color=col,
                   lw=0.9, label=f"abs. error, {lab}")
    s = d[(d.run == "clean") & (d.config == "ours")]
    a.semilogy(s.t, 3 * s[f"s_{AX[i]}"] * SCALE[i], color="k", lw=0.9, ls="--",
               label=r"$3\sigma$")
    lo = 3 * s[f"s_{AX[i]}"].min() * SCALE[i]
    a.set_ylim(max(lo * 1e-4, 1e-9), None)
h, l = ax[0, 0].get_legend_handles_labels()
fig.legend(h, l, ncol=3, loc="upper center", frameon=False)
save(fig, "dr_3sigma_noisefree.pdf")

# Noisy: traced runs, predicted +-3 sigma, +-3 x sample std.
runs = [r for r in d.run.unique() if r.isdigit()]
for c, (lab, col) in CFG.items():
    fig, ax = plt.subplots(3, 3, figsize=(6.6, 5.6), sharex=True)
    st = d[(d.run == "std") & (d.config == c)]
    for i, a in enumerate(ax.flat):
        deco(a, i)
        for r in runs:
            s = d[(d.run == r) & (d.config == c)]
            a.plot(s.t, s[f"e_{AX[i]}"] * SCALE[i], color=col, lw=0.4,
                   alpha=0.6, label=f"error, {len(runs)} runs" if r == runs[0] else None)
        cl = d[(d.run == "clean") & (d.config == c)]
        for sg in (1, -1):
            a.plot(cl.t, sg * 3 * cl[f"s_{AX[i]}"] * SCALE[i], color="k", lw=0.9,
                   ls="--", label=r"predicted $\pm3\sigma$" if sg == 1 else None)
            a.plot(st.t, sg * 3 * st[f"s_{AX[i]}"] * SCALE[i], color="#d55e00",
                   lw=0.9, ls=":",
                   label=r"$\pm3\times$ sample std (2000 runs)" if sg == 1 else None)
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, ncol=3, loc="upper center", frameon=False)
    fig.suptitle(lab, x=0.01, y=0.995, ha="left", fontsize=8)
    save(fig, f"dr_3sigma_noisy_{c}.pdf")

# One run: error of each method with its own predicted +-3 sigma (from the
# covariance of that run), noisy run 0 (linear) and the noise-free run (log).
for run, name in (("0", "dr_3sigma_run0.pdf"), ("clean", "dr_3sigma_run_clean.pdf")):
    fig, ax = plt.subplots(3, 3, figsize=(6.6, 5.6), sharex=True)
    for i, a in enumerate(ax.flat):
        deco(a, i)
        for c, (lab, col) in CFG.items():
            s = d[(d.run == run) & (d.config == c)]
            e = s[f"e_{AX[i]}"] * SCALE[i]
            sg = 3 * s[f"s_{AX[i]}"] * SCALE[i]
            ls = "--" if c == "ours" else "-"
            if run == "clean":
                a.semilogy(s.t, np.abs(e) + 1e-12, color=col, lw=0.9, ls=ls,
                           label=f"abs. error, {lab}")
                a.semilogy(s.t, sg, color=col, lw=1.4, ls=ls, alpha=0.5,
                           label=rf"$3\sigma$, {lab}")
                a.set_ylim(max(sg.min() * 1e-4, 1e-9), None)
            else:
                a.plot(s.t, e, color=col, lw=0.8, ls=ls, label=f"error, {lab}")
                a.plot(s.t, sg, color=col, lw=1.4, ls=ls, alpha=0.5,
                       label=rf"$\pm3\sigma$, {lab}")
                a.plot(s.t, -sg, color=col, lw=1.4, ls=ls, alpha=0.5)
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, ncol=2, loc="upper center", frameon=False)
    save(fig, name)
