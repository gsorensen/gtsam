"""Sim 1 with a long GNSS outage: Brossard against Ours.
Reads the run_sim1.sh manifest and writes, in <out dir>:
  outage_summary.tsv : RMSE, mean NEES and the percentage of samples above the
                       upper 95 % bound of the mean, for each phase,
  outage_nees.pdf    : mean NEES over time (rows: blocks, columns: cases),
  outage_rmse_sigma.pdf : RMS error and RMS predicted sigma over time (lag 2 s).
Usage: sim1_outage_analysis.py <manifest.tsv> <out dir> [t0 t1]
  t0 t1: time window of the figures (default 90 260).
Phases: take-off 0-80 s, flight 80-110 s and 210-600 s (GNSS), outage 1
110-210 s, recovery 210-240 s, outage 2 600-630 s.
"""
import os
import sys

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import chi2

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paper_sims import ERR, SCALE, nees, upper_cov  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"],
                     "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
                     "font.size": 8, "axes.grid": True, "grid.alpha": 0.3})
MAN, OUT = sys.argv[1], sys.argv[2]
T0, T1 = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else (90, 260)
PHASES = {"takeoff": [(0, 80)], "flight": [(80, 110), (210, 600)],
          "outage1": [(110, 210)], "recovery": [(210, 240)],
          "outage2": [(600, 630)]}
FILT = {"brossard": ("Brossard (simple)", "#cc79a7", "-"),
        "ours": ("Ours", "#0072b2", "--")}
CASE = {"2,2,2": "Known", "2,2,90": "Unknown"}
BLK = ["Att", "Vel", "Pos"]
UNIT = {"Att": "deg", "Vel": "m/s", "Pos": "m"}

m = pd.read_csv(MAN, sep="\t", header=None, dtype=str,
                names=["filter", "init", "lag", "bias", "run", "csv"])
rows, series = [], []
for (f, init, lag), g in m.groupby(["filter", "init", "lag"], sort=False):
    dfs = [pd.read_csv(c) for c in g.csv]
    t = dfs[0].t.to_numpy()
    R = len(dfs)
    up = chi2.ppf(0.975, 3 * R) / R
    for b in BLK:
        E2 = np.stack([(d[ERR[b]].to_numpy() ** 2).sum(axis=1) for d in dfs])
        V = np.stack([np.trace(upper_cov(d, b), axis1=1, axis2=2) for d in dfs])
        N = np.nanmean(np.stack([nees(d, b) for d in dfs]), axis=0)
        series.append(pd.DataFrame(dict(
            filter=f, init=init, lag=lag, block=b, t=t, nees=N,
            rms_err=SCALE[b] * np.sqrt(E2.mean(axis=0)),
            rms_sig=SCALE[b] * np.sqrt(V.mean(axis=0)))))
        for ph, spans in PHASES.items():
            w = np.zeros_like(t, dtype=bool)
            for a, c in spans:
                w |= (t >= a) & (t < c)
            rows.append(dict(filter=f, init=init, lag=lag, phase=ph, block=b,
                             runs=R, rmse=SCALE[b] * np.sqrt(E2[:, w].mean()),
                             nees=N[w].mean(), above=100 * (N[w] > up).mean()))
s = pd.concat(series)
r = pd.DataFrame(rows)
os.makedirs(OUT, exist_ok=True)
r.to_csv(os.path.join(OUT, "outage_summary.tsv"), sep="\t", index=False,
         float_format="%.5g")
R = int(r.runs.max())
lo, hi = chi2.ppf([0.025, 0.975], 3 * R) / R


def deco(a):
    a.axvspan(110, 210, color="0.9", lw=0, zorder=0)
    a.axvspan(600, 630, color="0.9", lw=0, zorder=0)
    a.set_xlim(T0, T1)


# Mean NEES over time: rows blocks, columns (heading, lag).
cases = [(i, l) for i in CASE for l in sorted(m.lag.unique(), key=float)]
fig, ax = plt.subplots(3, len(cases), figsize=(6.6, 4.8), sharex=True,
                       sharey="row", squeeze=False)
for j, (init, lag) in enumerate(cases):
    for i, b in enumerate(BLK):
        a = ax[i, j]
        deco(a)
        a.axhline(lo, color="k", lw=0.5, ls=":")
        a.axhline(hi, color="k", lw=0.5, ls=":")
        a.axhline(3, color="k", lw=0.6)
        for f, (lab, col, ls) in FILT.items():
            q = s[(s["filter"] == f) & (s.init == init) & (s.lag == lag) & (s.block == b)]
            q = q[(q.t >= T0) & (q.t <= T1)]
            a.plot(q.t, q.nees, color=col, ls=ls, lw=1, label=lab)
        if i == 0:
            a.set_title(f"{CASE[init]}, lag {lag} s")
        if j == 0:
            a.set_ylabel(f"{b}. NEES")
        if i == 2:
            a.set_xlabel("Time [s]")
h, l = ax[0, 0].get_legend_handles_labels()
fig.legend(h, l, ncol=2, loc="upper center", frameon=False)
fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.94))
fig.savefig(os.path.join(OUT, "outage_nees.pdf"))
plt.close(fig)

# RMS error and RMS sigma, lag 2 s: rows blocks, columns heading.
fig, ax = plt.subplots(3, 2, figsize=(6.6, 4.8), sharex=True, squeeze=False)
lag = sorted(m.lag.unique(), key=float)[0]
for j, init in enumerate(CASE):
    for i, b in enumerate(BLK):
        a = ax[i, j]
        deco(a)
        for f, (lab, col, ls) in FILT.items():
            q = s[(s["filter"] == f) & (s.init == init) & (s.lag == lag) & (s.block == b)]
            q = q[(q.t >= T0) & (q.t <= T1)]
            a.plot(q.t, q.rms_err, color=col, ls=ls, lw=1, label=f"RMS error, {lab}")
            a.plot(q.t, q.rms_sig, color=col, ls=ls, lw=1.6, alpha=0.45,
                   label=rf"RMS $\sigma$, {lab}")
        if i == 0:
            a.set_title(f"{CASE[init]} heading, lag {lag} s")
        a.set_ylabel(f"{b}. [{UNIT[b]}]")
        if i == 2:
            a.set_xlabel("Time [s]")
h, l = ax[0, 0].get_legend_handles_labels()
fig.legend(h, l, ncol=2, loc="upper center", frameon=False)
fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.92))
fig.savefig(os.path.join(OUT, "outage_rmse_sigma.pdf"))
plt.close(fig)

# Console summary: outage phases and the sigma ratio at the end of outage 1.
p = r.pivot_table(index=["init", "lag", "block", "phase"], columns="filter",
                  values=["rmse", "nees", "above"])
print(p.loc[(slice(None), slice(None), slice(None),
             ["outage1", "recovery", "outage2"]), :].round(3).to_string())
for (init, lag), _ in r.groupby(["init", "lag"]):
    for b in BLK:
        q = s[(s.init == init) & (s.lag == lag) & (s.block == b) & (s.t == s.t[s.t < 210].max())]
        if len(q) == 2:
            sb, so = (q[q["filter"] == k].rms_sig.iloc[0] for k in ("brossard", "ours"))
            print(f"{CASE[init]} lag {lag} {b}: RMS sigma at 210 s B {sb:.4g} O {so:.4g} ratio-1 {sb / so - 1:.2e}")
