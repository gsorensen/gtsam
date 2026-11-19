"""Analysis of run_rate_rotation.sh: smoother and dead reckoning against the
peak |omega| dt of each case (IMU rate x roll-ramp time).
Writes, in <out dir>:
  smoother_summary.tsv : RMSE, mean NEES and RMS sigma / RMS sigma of Van Loan
                         for each case, filter, phase and block,
  dr_summary.tsv       : dead reckoning, time-mean NEES (truth and noise-free
                         references) and the largest |sigma / sigma_VL - 1|,
  rate_rotation.pdf    : the main values against |omega|_max dt.
Usage: rate_rotation_analysis.py <sweep root> <out dir>
Phases: "aided" 20-60 s and 90-120 s (S-turns with GNSS), "outage" 60-90 s.
"""
import glob
import os
import re
import sys

import matplotlib
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paper_sims import ERR, SCALE, nees, upper_cov  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"],
                     "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
                     "font.size": 8, "axes.grid": True, "grid.alpha": 0.3})
ROOT, OUT = sys.argv[1], sys.argv[2]
PHASES = {"aided": [(20, 60), (90, 120)], "outage": [(60, 90)]}
BLK = ["Att", "Vel", "Pos"]
FILT = {"gtsam": ("GTSAM", "#009e73", "D"), "brossard": ("Brossard", "#cc79a7", "s"),
        "ours": ("Ours", "#0072b2", "^"), "vanloan": ("Van Loan", "#e69f00", "x")}
DRCFG = ["brossard", "ours", "vanloan"]

srows, drows = [], []
for cdir in sorted(glob.glob(os.path.join(ROOT, "hz*_ramp*"))):
    m = re.search(r"hz(\d+)_ramp([\d.]+)$", cdir)
    hz, ramp = int(m.group(1)), float(m.group(2))
    g = open(os.path.join(cdir, "results", "generator.txt")).read()
    wmax = float(re.search(r"max body rate ([\d.]+) rad/s", g).group(1))
    case = dict(hz=hz, ramp=ramp, wmax=wmax, wdt=wmax / hz)
    # Smoother.
    man = pd.read_csv(os.path.join(cdir, "results", "manifest.tsv"), sep="\t",
                      header=None, dtype=str,
                      names=["filter", "init", "lag", "bias", "run", "csv"])
    sig = {}
    for f, gr in man.groupby("filter"):
        dfs = [pd.read_csv(c) for c in gr.csv]
        t = dfs[0].t.to_numpy()
        for b in BLK:
            E2 = np.stack([(d[ERR[b]].to_numpy() ** 2).sum(axis=1) for d in dfs])
            V = np.stack([np.trace(upper_cov(d, b), axis1=1, axis2=2) for d in dfs])
            N = np.nanmean(np.stack([nees(d, b) for d in dfs]), axis=0)
            for ph, spans in PHASES.items():
                w = np.zeros_like(t, dtype=bool)
                for a, c in spans:
                    w |= (t >= a) & (t < c)
                sig[(f, b, ph)] = np.sqrt(V[:, w].mean())
                srows.append(dict(**case, filter=f, block=b, phase=ph, runs=len(dfs),
                                  rmse=SCALE[b] * np.sqrt(E2[:, w].mean()),
                                  nees=N[w].mean(),
                                  rms_sigma=SCALE[b] * np.sqrt(V[:, w].mean())))
    for r in srows:
        if r["hz"] == hz and r["ramp"] == ramp:
            r["sig_ratio_vl"] = (sig[(r["filter"], r["block"], r["phase"])]
                                 / sig[("vanloan", r["block"], r["phase"])])
    # Dead reckoning.
    for b in (0, 1):
        d = pd.read_csv(os.path.join(cdir, "dr", f"dr_bias{b}.tsv"), sep="\t")
        ncol = [c for c in d.columns if re.fullmatch(r"nees\d+", c)][0]
        vl = d[(d.config == "vanloan") & (d.ref == "truth")].set_index("t")
        for cf in DRCFG:
            s = {ref: d[(d.config == cf) & (d.ref == ref)].set_index("t")
                 for ref in ("truth", "clean")}
            row = dict(**case, bias=b, config=cf, dim=int(ncol[4:]),
                       nees_truth=s["truth"][ncol].mean(),
                       nees_clean=s["clean"][ncol].mean())
            for blk in ("theta", "nu", "rho"):
                q = s["truth"][f"sig_{blk}"] / vl[f"sig_{blk}"] - 1
                row[f"sig_gap_{blk}"] = q.abs().max()
            log = open(os.path.join(cdir, "dr", f"dr_bias{b}.log")).read()
            e = re.search(rf"{cf}: position ([\d.e+-]+) m, velocity ([\d.e+-]+) m/s", log)
            row["clean_dr_pos"], row["clean_dr_vel"] = float(e.group(1)), float(e.group(2))
            drows.append(row)

S, D = pd.DataFrame(srows), pd.DataFrame(drows)
os.makedirs(OUT, exist_ok=True)
S.to_csv(os.path.join(OUT, "smoother_summary.tsv"), sep="\t", index=False, float_format="%.5g")
D.to_csv(os.path.join(OUT, "dr_summary.tsv"), sep="\t", index=False, float_format="%.5g")

# Figure: 2 x 3 against |omega|_max dt.
fig, ax = plt.subplots(2, 3, figsize=(7.0, 4.4))
d0 = D[D.bias == 0]
for cf in DRCFG:
    lab, col, mk = FILT[cf]
    q = d0[d0.config == cf].sort_values("wdt")
    ax[0, 0].plot(q.wdt, q.nees_clean, marker=mk, color=col, ls="none", ms=4, label=lab)
    ax[0, 1].semilogy(q.wdt, np.maximum(q[["sig_gap_nu", "sig_gap_rho"]].max(axis=1), 1e-12),
                      marker=mk, color=col, ls="none", ms=4, label=lab)
    ax[0, 2].semilogy(q.wdt, q.clean_dr_pos, marker=mk, color=col, ls="none", ms=4, label=lab)
ax[0, 0].axhline(9, color="k", lw=0.6)
ax[0, 0].set_title("DR: mean NEES (9-d), noise-free ref.")
ax[0, 1].set_title(r"DR: max $|\sigma/\sigma_\mathrm{VL}-1|$ (vel., pos.)")
ax[0, 2].set_title("DR: noise-free pos. error [m]")
so = S[(S.phase == "outage")]
for f, (lab, col, mk) in FILT.items():
    for j, (b, title) in enumerate([("Vel", "Smoother outage: vel. NEES"),
                                    ("Pos", "Smoother outage: pos. RMSE [m]")]):
        q = so[(so["filter"] == f) & (so.block == b)].sort_values("wdt")
        y = q.nees if b == "Vel" else q.rmse
        ax[1, j].plot(q.wdt, y, marker=mk, color=col, ls="none", ms=4, label=lab)
        ax[1, j].set_title(title)
    q = so[(so["filter"] == f) & (so.block == "Pos")].sort_values("wdt")
    ax[1, 2].plot(q.wdt, q.sig_ratio_vl, marker=mk, color=col, ls="none", ms=4, label=lab)
ax[1, 0].axhline(3, color="k", lw=0.6)
ax[1, 2].axhline(1, color="k", lw=0.6)
ax[1, 2].set_title(r"Smoother outage: RMS $\sigma_\mathrm{pos}/\sigma_\mathrm{VL}$")
ax[1, 0].set_yscale("log")
ax[1, 1].set_yscale("log")
for a in ax.flat:
    a.set_xscale("log")
    a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.set_xlabel(r"$\Vert\omega\Vert_{\max}\,\Delta t$ [rad]")
h, l = ax[1, 0].get_legend_handles_labels()
fig.legend(h, l, ncol=4, loc="upper center", frameon=False)
fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.94))
fig.savefig(os.path.join(OUT, "rate_rotation.pdf"))

pd.set_option("display.width", 200)
print(D[D.bias == 0][["hz", "ramp", "wdt", "config", "nees_truth", "nees_clean",
                       "sig_gap_nu", "sig_gap_rho", "clean_dr_pos"]].round(4).to_string(index=False))
print(so.pivot_table(index=["hz", "ramp", "wdt", "block"], columns="filter",
                     values=["rmse", "nees"]).round(3).to_string())
