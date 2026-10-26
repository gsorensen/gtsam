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

State RMSE over all runs (rmse_summary.tsv), for each (initial attitude
sigma, lag, filter) and for the full flight and each phase (--phases):
attitude [deg], velocity [m/s], position [m], accelerometer bias [mg] and
gyro bias [deg/h] (norm over the axes). With --latex-dir, one LaTeX table
for each initial attitude sigma and phase: <tag>_rmse_att<sigma>_<phase>.tex
(phase "full" for the full flight).

Usage: mems_covariance_analysis.py <manifest.tsv> --out-dir DIR
           [--windows 0-60,60-120,...] [--phases name:a-b,...]
           [--latex-dir DIR] [--tag TAG]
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
WINDOWS = [(0, 60), (60, 120), (120, 300), (300, 1800)]  # default: 30 min flight
RMSE_BLOCKS = OrderedDict([
    ("Att", (["att_err_roll", "att_err_pitch", "att_err_yaw"], np.degrees(1.0))),
    ("Vel", (["vel_err_n", "vel_err_e", "vel_err_d"], 1.0)),
    ("Pos", (["pos_err_n", "pos_err_e", "pos_err_d"], 1.0)),
    ("AccB", (["acc_bias_err_x", "acc_bias_err_y", "acc_bias_err_z"],
              1000.0 / 9.81)),
    ("GyrB", (["gyro_bias_err_x", "gyro_bias_err_y", "gyro_bias_err_z"],
              np.degrees(1.0) * 3600.0)),
])
RMSE_HEAD = {"Att": "Att.\\ [deg]", "Vel": "Vel.\\ [m/s]", "Pos": "Pos.\\ [m]",
             "AccB": "Acc.\\ bias [mg]", "GyrB": "Gyro bias [deg/h]"}
INIT_TEXT = {"2,2,90": "unknown heading", "2,2,2": "known heading"}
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
    ap.add_argument("--windows", default=None,
                    help="time windows a-b,c-d,... [s] (default: 30 min flight)")
    ap.add_argument("--latex-dir", default=None)
    ap.add_argument("--phases", default=None,
                    help="RMSE phases name:a-b,... [s] (default: full flight only)")
    ap.add_argument("--tag", default="mems_short")
    args = ap.parse_args()
    phases = [("full", -np.inf, np.inf)]
    if args.phases:
        for p in args.phases.split(","):
            name, w = p.split(":")
            a, b = (float(x) for x in w.split("-"))
            phases.append((name, a, b))
    global WINDOWS
    if args.windows:
        WINDOWS = [tuple(int(x) for x in w.split("-"))
                   for w in args.windows.split(",")]
    fig_dir = os.path.join(args.out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    m = pd.read_csv(args.manifest, sep="\t", header=None, dtype=str,
                    names=["lag", "init", "pose", "bias", "run", "csv"])
    lags = sorted(m.lag.unique(), key=float)
    rows = []
    rmse_rows = []
    series = {}  # (init, lag, pose, bias) -> dict of time series
    for (init, lag, pose, bias), g in m.groupby(["init", "lag", "pose", "bias"]):
        dfs = [pd.read_csv(c) for c in g.csv]
        t = dfs[0]["t"].to_numpy()
        R = len(dfs)
        for name, a, b in phases:
            w = (t >= a) & (t < b)
            rr = dict(init=init, lag=float(lag), pose=pose, bias=bias, runs=R,
                      phase=name, t0=a, t1=b)
            for blk, (cols, scale) in RMSE_BLOCKS.items():
                rr[blk] = scale * np.sqrt(np.mean(
                    [(d[cols].to_numpy()[w] ** 2).sum(1).mean() for d in dfs]))
            rmse_rows.append(rr)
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
    rmse = pd.DataFrame(rmse_rows)
    rmse.to_csv(os.path.join(args.out_dir, "rmse_summary.tsv"), sep="\t",
                index=False, float_format="%.6g")
    if args.latex_dir:
        write_rmse_latex(rmse, lags, args.latex_dir, args.tag)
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


def write_rmse_latex(rmse, lags, out_dir, tag):
    """One LaTeX table for each initial attitude sigma and phase: state RMSE
    over all runs; rows lag x filter."""
    os.makedirs(out_dir, exist_ok=True)
    for (init, phase), sub in rmse.groupby(["init", "phase"], sort=False):
        R = int(sub.runs.max())
        t0, t1 = sub.t0.iloc[0], sub.t1.iloc[0]
        span = ("the full flight" if phase == "full"
                else f"the {phase} phase ({t0:.0f}--{t1:.0f} s)")
        lines = [r"% Requires \usepackage{booktabs}.", r"\begin{table}[!t]",
                 r"\renewcommand{\arraystretch}{1.15}",
                 rf"\caption{{Sim 1 ({INIT_TEXT.get(init, init)}, initial "
                 rf"attitude $\sigma$ = {init.replace(',', '/')} deg): state RMSE "
                 rf"over {span}, averaged over $N={R}$ Monte Carlo runs.}}",
                 rf"\label{{tab:{tag}_rmse_att{init.replace(',', '_')}_{phase}}}",
                 r"\centering", r"\begin{tabular}{llccccc}", r"\toprule",
                 "Lag & Filter & " + " & ".join(RMSE_HEAD[b] for b in RMSE_BLOCKS)
                 + r" \\", r"\midrule"]
        for i, lag in enumerate(lags):
            if i:
                lines.append(r"\midrule")
            for pose in ("SE3", "SE23"):
                for bias in ("cb", "gm"):
                    s = sub[(sub.lag == float(lag)) & (sub.pose == pose) &
                            (sub.bias == bias)]
                    if s.empty:
                        continue
                    x = s.iloc[0]
                    name = ("SE(3)" if pose == "SE3" else r"SE$_2$(3)") + "+" + bias.upper()
                    cells = [f"{x[b]:.3g}" for b in RMSE_BLOCKS]
                    lines.append(f"{lag} s & {name} & " + " & ".join(cells) + r" \\")
        lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
        path = os.path.join(out_dir,
                            f"{tag}_rmse_att{init.replace(',', '_')}_{phase}.tex")
        with open(path, "w") as fh:
            fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
