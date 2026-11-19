"""Analysis of run_bledar_models.sh: 3-sigma growth in the GNSS outages of
the BLEDAR flight for six models, against the position error (RTK).
Writes, in <out dir>:
  summary.tsv          : for each case (rate, window, length) and model, the
                         3-sigma before the outage and at its end (horizontal
                         and down position and velocity, roll, pitch, yaw),
                         the position error at the end, and the ratios of the
                         3-sigma at the end to Van Loan,
  growth_hz<rate>.pdf  : 3-sigma and error over the longest outage of each
                         window (rows: windows; columns: horizontal position,
                         horizontal velocity, yaw),
  ratio.pdf            : 3-sigma at the outage end over Van Loan, against
                         the outage length (both rates),
and, if the runs without outage exist (hz<rate>_full, PARS aiding):
  full.tsv             : for each rate and model, in the PARS phase (from
                         T_FULL s), the RMSE and the median 3-sigma
                         (horizontal and down position, horizontal
                         velocity, yaw), the fraction of samples with the
                         error outside 3-sigma, and the median 3-sigma over
                         Van Loan,
  full_hz<rate>.pdf    : 3-sigma and error over the PARS phase.
Usage: bledar_models_analysis.py <root> <out dir>
"""
import glob
import os
import re
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"],
                     "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
                     "font.size": 8, "axes.grid": True, "grid.alpha": 0.3})
ROOT, OUT = sys.argv[1], sys.argv[2]
MODELS = [("gtsam", "GTSAM", "#009e73", "-"), ("brossard", "Brossard", "#cc79a7", "-"),
          ("ours", "Ours", "#0072b2", "--"), ("vanloan", "Van Loan", "#e69f00", ":"),
          ("liekf", "LIEKF", "#56b4e9", "-"), ("eskf", "ESKF", "#d55e00", "--")]
PHASE = {815: "descent", 1050: "hover", 1110: "manoeuvre"}
T_FULL = 420.0  # start of the full-PARS statistics [s] (switch at 400 s)


def quant(r):
    """3-sigma (horizontal and down; attitude in deg) and errors of one row."""
    return dict(
        pos_h=np.hypot(r.sig3_pos_n, r.sig3_pos_e), pos_d=r.sig3_pos_d,
        vel_h=np.hypot(r.sig3_vel_n, r.sig3_vel_e), vel_d=r.sig3_vel_d,
        roll=np.degrees(r.sig3_roll), pitch=np.degrees(r.sig3_pitch),
        yaw=np.degrees(r.sig3_yaw),
        err_h=np.hypot(r.pos_err_n, r.pos_err_e), err_d=abs(r.pos_err_d))


rows, data = [], {}
for c in sorted(glob.glob(os.path.join(ROOT, "hz*_t*_len*"))):
    m = re.search(r"hz(\d+)_t(\d+)_len(\d+)$", c)
    hz, t0, ln = map(int, m.groups())
    for key, *_ in MODELS:
        f = os.path.join(c, f"{key}.csv")
        if not os.path.exists(f):
            print("missing", f)
            continue
        d = pd.read_csv(f)
        data[(hz, t0, ln, key)] = d
        a = quant(d[d.t < t0].iloc[-1])
        b = quant(d[d.t < t0 + ln].iloc[-1])
        r = dict(hz=hz, t0=t0, phase=PHASE.get(t0, ""), len=ln, model=key)
        r.update({f"{k}_start": v for k, v in a.items() if not k.startswith("err")})
        r.update({f"{k}_end": v for k, v in b.items()})
        rows.append(r)
S = pd.DataFrame(rows)
for k in ["pos_h", "pos_d", "vel_h", "vel_d", "roll", "pitch", "yaw"]:
    ref = S[S.model == "vanloan"].set_index(["hz", "t0", "len"])[f"{k}_end"]
    S[f"{k}_ratio_vl"] = [r[f"{k}_end"] / ref[(r.hz, r.t0, r.len)] for _, r in S.iterrows()]
os.makedirs(OUT, exist_ok=True)
S.to_csv(os.path.join(OUT, "summary.tsv"), sep="\t", index=False, float_format="%.6g")

# Growth over the longest outage of each window.
lmax = S["len"].max()
for hz in sorted(S.hz.unique()):
    wins = sorted(S.t0.unique())
    fig, ax = plt.subplots(len(wins), 3, figsize=(7.0, 1.9 * len(wins)), squeeze=False)
    for i, t0 in enumerate(wins):
        for key, lab, col, ls in MODELS:
            d = data.get((hz, t0, lmax, key))
            if d is None:
                continue
            w = (d.t >= t0 - 5) & (d.t <= t0 + lmax + 5)
            q = d[w]
            tt = q.t - t0
            ax[i, 0].semilogy(tt, np.hypot(q.sig3_pos_n, q.sig3_pos_e), color=col, ls=ls, lw=0.9, label=lab)
            ax[i, 1].semilogy(tt, np.hypot(q.sig3_vel_n, q.sig3_vel_e), color=col, ls=ls, lw=0.9)
            ax[i, 2].plot(tt, np.degrees(q.sig3_yaw), color=col, ls=ls, lw=0.9)
        d = data[(hz, t0, lmax, "ours")]
        q = d[(d.t >= t0 - 5) & (d.t <= t0 + lmax + 5)]
        ax[i, 0].semilogy(q.t - t0, np.hypot(q.pos_err_n, q.pos_err_e).clip(1e-3), color="k", lw=0.8,
                          label="error (Ours)")
        for a in ax[i]:
            a.axvspan(0, lmax, color="0.9", lw=0)
        ax[i, 0].set_ylabel(f"{t0} s ({PHASE.get(t0, '')})")
    ax[0, 0].set_title(r"Hor. position: $3\sigma$, error [m]")
    ax[0, 1].set_title(r"Hor. velocity: $3\sigma$ [m/s]")
    ax[0, 2].set_title(r"Yaw: $3\sigma$ [deg]")
    for a in ax[-1]:
        a.set_xlabel("Time from outage start [s]")
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, ncol=7, loc="upper center", frameon=False)
    fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(OUT, f"growth_hz{hz}.pdf"))
    plt.close(fig)

# Ratio to Van Loan at the outage end.
rates = sorted(S.hz.unique())
fig, ax = plt.subplots(len(rates), 3, figsize=(7.0, 2.0 * len(rates)), squeeze=False)
for i, hz in enumerate(rates):
    for key, lab, col, ls in MODELS:
        q = S[(S.hz == hz) & (S.model == key)].groupby("len").mean(numeric_only=True)
        for j, k in enumerate(["pos_h", "vel_h", "yaw"]):
            ax[i, j].plot(q.index, q[f"{k}_ratio_vl"], marker="o", ms=3, color=col, ls=ls, lw=0.9, label=lab)
    ax[i, 0].set_ylabel(f"{hz} Hz: " + r"$\sigma/\sigma_\mathrm{VL}$")
for j, t in enumerate(["Hor. position", "Hor. velocity", "Yaw"]):
    ax[0, j].set_title(t + " (mean of the windows)")
    ax[-1, j].set_xlabel("Outage length [s]")
h, l = ax[0, 0].get_legend_handles_labels()
fig.legend(h, l, ncol=6, loc="upper center", frameon=False)
fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.92))
fig.savefig(os.path.join(OUT, "ratio.pdf"))

pd.set_option("display.width", 220)
cols = ["hz", "phase", "len", "model", "pos_h_end", "pos_d_end", "vel_h_end", "yaw_end",
        "err_h_end", "err_d_end", "pos_h_ratio_vl", "vel_h_ratio_vl", "yaw_ratio_vl"]
print(S[cols].round(3).to_string(index=False))

# Runs without outage (PARS aiding): statistics over the PARS phase.
full = {}
for c in sorted(glob.glob(os.path.join(ROOT, "hz*_full"))):
    hz = int(re.search(r"hz(\d+)_full$", c).group(1))
    for key, *_ in MODELS:
        f = os.path.join(c, f"{key}.csv")
        if os.path.exists(f):
            d = pd.read_csv(f)
            full[(hz, key)] = d[d.t >= T_FULL]
if full:
    rows = []
    for (hz, key), d in full.items():
        q = quant(d)
        r = dict(hz=hz, model=key,
                 rmse_h=np.sqrt(np.mean(q["err_h"] ** 2)), rmse_d=np.sqrt(np.mean(q["err_d"] ** 2)))
        for k in ["pos_h", "pos_d", "vel_h", "yaw"]:
            r[f"{k}_med"] = np.median(q[k])
        for a in "ned":
            r[f"out_{a}"] = (d[f"pos_err_{a}"].abs() > d[f"sig3_pos_{a}"]).mean()
        rows.append(r)
    F = pd.DataFrame(rows)
    for k in ["pos_h", "pos_d", "vel_h", "yaw"]:
        ref = F[F.model == "vanloan"].set_index("hz")[f"{k}_med"]
        F[f"{k}_ratio_vl"] = F[f"{k}_med"] / F.hz.map(ref)
    F.to_csv(os.path.join(OUT, "full.tsv"), sep="\t", index=False, float_format="%.6g")
    print(F.round(3).to_string(index=False))
    for hz in sorted(F.hz.unique()):
        fig, ax = plt.subplots(3, 1, figsize=(7.0, 5.4), sharex=True)
        for key, lab, col, ls in MODELS:
            d = full.get((hz, key))
            if d is None:
                continue
            q = quant(d)
            ax[0].plot(d.t, q["pos_h"], color=col, ls=ls, lw=0.7, label=lab)
            ax[1].plot(d.t, q["pos_d"], color=col, ls=ls, lw=0.7)
            ax[2].plot(d.t, q["yaw"], color=col, ls=ls, lw=0.7)
        d = full[(hz, "ours")]
        q = quant(d)
        ax[0].plot(d.t, q["err_h"], color="k", lw=0.5, label="error (Ours)")
        ax[1].plot(d.t, q["err_d"], color="k", lw=0.5)
        ax[0].set_ylabel(r"Hor. pos.: $3\sigma$, error [m]")
        ax[1].set_ylabel(r"Down pos.: $3\sigma$, error [m]")
        ax[2].set_ylabel(r"Yaw: $3\sigma$ [deg]")
        ax[0].set_ylim(0, 30)
        ax[1].set_ylim(0, 40)
        ax[-1].set_xlabel("Time [s]")
        h, l = ax[0].get_legend_handles_labels()
        fig.legend(h, l, ncol=7, loc="upper center", frameon=False)
        fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.95))
        fig.savefig(os.path.join(OUT, f"full_hz{hz}.pdf"))
        plt.close(fig)
