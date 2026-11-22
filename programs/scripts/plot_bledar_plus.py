#!/usr/bin/env python3
"""Plots and tables of run_bledar_plus against the DUNE autopilot.

For each case (flight, mode):
  bledar_plus_f<F>_<mode>_3sigma.pdf  error (estimate - DUNE) of position,
                                      velocity and attitude with +-3 sigma
  bledar_plus_f<F>_<mode>_nis.pdf     NIS over time of each scalar aiding
                                      measurement (DF az, DF el, CS, UWB),
                                      nominal value 1, two-sided 95 % chi2(1)
                                      bounds
and for all cases:
  bledar_plus_rmse_table.tex          RMSE after the handover against DUNE

Usage: plot_bledar_plus.py <results root> <data root> <paper dir> <cases>
  cases: comma-separated G:mode:handover, e.g. 2:dfcs:1193,4s:cs:286
  G is the case group: results root/f<G>/est_<mode>.csv, nis_<mode>.csv;
  the flight is the number in G (data root/f<flight>/dune.csv). Groups:
  4s = flight 4 until the R5 CS stops, 4l = flight 4, DF+CS with R1.
  Figures go to <paper dir>/figures, the table to <paper dir>/tables.
"""
import os
import sys

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import chi2

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"],
                     "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
                     "font.size": 8, "axes.grid": True, "grid.alpha": 0.3})
MODE = {"dfcs": "DF+CS", "dfbaro": "DF+baro", "cs": "CS multilateration",
        "uwb": "UWB multilateration"}
ERR = [("pn", "$p_N$ [m]"), ("pe", "$p_E$ [m]"), ("pd", "$p_D$ [m]"),
       ("vn", "$v_N$ [m/s]"), ("ve", "$v_E$ [m/s]"), ("vd", "$v_D$ [m/s]"),
       ("roll", "Roll [deg]"), ("pitch", "Pitch [deg]"), ("yaw", "Yaw [deg]")]
ANG = {"roll", "pitch", "yaw"}
GROUP = {"4s": "4 (to 561 s)", "4l": "4"}  # others: the flight number
LO, HI = chi2.ppf(0.025, 1), chi2.ppf(0.975, 1)
SRC = [("df_az", "DF azimuth"), ("df_el", "DF elevation"), ("cs", "CS range"),
       ("uwb", "UWB range"), ("baro", "Baro height")]


def errors(est, dune):
    """Estimate - DUNE at the estimate times (DUNE linearly interpolated)."""
    t = est.time.to_numpy()
    e = {}
    for c, _ in ERR:
        ref = dune[c].to_numpy()
        if c in ANG:
            ref = np.unwrap(ref)
        r = np.interp(t, dune.time, ref)
        d = est[c].to_numpy() - r
        e[c] = np.rad2deg(np.angle(np.exp(1j * d))) if c in ANG else d
    ok = (t >= dune.time.iloc[0]) & (t <= dune.time.iloc[-1])
    return pd.DataFrame(e)[ok], est[ok]


def plot_3sigma(e, est, t_ho, title, path):
    fig, axs = plt.subplots(3, 3, figsize=(7.2, 5.4), sharex=True)
    t = est.time.to_numpy()
    for ax, (c, lbl) in zip(axs.T.ravel(), ERR):
        s = 3 * est["s_" + c].to_numpy() * (180 / np.pi if c in ANG else 1)
        ax.fill_between(t, -s, s, color="#0072b2", alpha=0.2, lw=0,
                        label=r"$\pm 3\sigma$")
        ax.plot(t, e[c], color="#d55e00", lw=0.6, label="error")
        ax.axvline(t_ho, color="k", ls="--", lw=0.6)
        ax.set_ylabel(lbl)
        lim = np.nanpercentile(np.abs(np.r_[e[c][t >= t_ho], s[t >= t_ho]]), 99.5)
        ax.set_ylim(-1.2 * lim, 1.2 * lim)
    for ax in axs[-1]:
        ax.set_xlabel("TOV [s]")
    axs[0, 0].legend(loc="upper left", fontsize=6)
    fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_nis(nis, title, path):
    srcs = [(s, l) for s, l in SRC if (nis.source == s).any()]
    fig, axs = plt.subplots(len(srcs), 1, figsize=(7.2, 1.6 * len(srcs) + 0.6),
                            sharex=True, squeeze=False)
    summary = []
    for ax, (s, lbl) in zip(axs[:, 0], srcs):
        d = nis[nis.source == s]
        for ch, g in d.groupby("channel"):
            name = lbl if s.startswith("df") else f"{lbl[:3]} {ch}"
            ax.semilogy(g.time, g.nis, ".", ms=1.5, label=name)
        ax.axhline(1.0, color="k", lw=0.8)
        ax.axhline(LO, color="k", ls="--", lw=0.6)
        ax.axhline(HI, color="k", ls="--", lw=0.6)
        inside = 100 * np.mean((d.nis >= LO) & (d.nis <= HI))
        above = 100 * np.mean(d.nis > HI)
        ax.set_title(f"{lbl}: n = {len(d)}, mean NIS {d.nis.mean():.2f}, "
                     f"median {d.nis.median():.2f}, in 95 % bounds {inside:.1f} %",
                     fontsize=7)
        ax.set_ylabel("NIS")
        ax.set_ylim(1e-6, 1e4)
        if d.channel.nunique() > 1:
            ax.legend(loc="upper right", fontsize=6, markerscale=4, ncol=5)
        summary.append((lbl, len(d), d.nis.mean(), d.nis.median(), inside, above))
    axs[-1, 0].set_xlabel("TOV [s]")
    fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return summary


def main():
    res, data, paper, cases = sys.argv[1:5]
    os.makedirs(f"{paper}/figures", exist_ok=True)
    os.makedirs(f"{paper}/tables", exist_ok=True)
    rows = []
    for case in cases.split(","):
        f, mode, t_ho = case.split(":")
        t_ho = float(t_ho)
        fl = "".join(ch for ch in f if ch.isdigit())
        est = pd.read_csv(f"{res}/f{f}/est_{mode}.csv")
        dune = pd.read_csv(f"{data}/f{fl}/dune.csv").rename(
            columns={"n": "pn", "e": "pe", "d": "pd"})
        nis = pd.read_csv(f"{res}/f{f}/nis_{mode}.csv")
        e, est = errors(est, dune)
        name = MODE[mode] + (" (R1)" if f == "4l" and mode == "dfcs" else "")
        title = f"Flight {GROUP.get(f, f)}, {name} (handover at {t_ho:.0f} s)"
        plot_3sigma(e, est, t_ho, title,
                    f"{paper}/figures/bledar_plus_f{f}_{mode}_3sigma.pdf")
        summ = plot_nis(nis, title, f"{paper}/figures/bledar_plus_f{f}_{mode}_nis.pdf")
        a = e[est.time.to_numpy() >= t_ho]
        r = {c: np.sqrt(np.mean(a[c] ** 2)) for c, _ in ERR}
        r["p3"] = np.sqrt(np.mean(a.pn ** 2 + a.pe ** 2 + a.pd ** 2))
        r["v3"] = np.sqrt(np.mean(a.vn ** 2 + a.ve ** 2 + a.vd ** 2))
        rows.append((GROUP.get(f, f), name, r))
        print(f"\n== {title}: {len(a)} rows after handover, "
              f"{a.index.size and est.time.iloc[-1] - t_ho:.0f} s")
        print("  RMSE pos N/E/D/3D [m] " + " ".join(f"{r[c]:.2f}" for c in
                                                  ["pn", "pe", "pd", "p3"]))
        print("  RMSE vel N/E/D/3D [m/s] " + " ".join(f"{r[c]:.2f}" for c in
                                                    ["vn", "ve", "vd", "v3"]))
        print("  RMSE att R/P/Y [deg] " + " ".join(f"{r[c]:.2f}" for c in
                                                 ["roll", "pitch", "yaw"]))
        for lbl, n, mean, med, inside, above in summ:
            print(f"  NIS {lbl:13s} n={n:6d} mean {mean:8.2f} median {med:6.2f} "
                  f"in bounds {inside:5.1f} % above {above:5.1f} %")

    lines = [r"\begin{tabular}{llrrrrrrrrrrr}", r"\toprule",
             r" & & \multicolumn{4}{c}{Position [m]} & \multicolumn{4}{c}"
             r"{Velocity [m/s]} & \multicolumn{3}{c}{Attitude [deg]} \\",
             r"\cmidrule(lr){3-6}\cmidrule(lr){7-10}\cmidrule(lr){11-13}",
             r"Flight & Aiding & N & E & D & 3D & N & E & D & 3D & Roll & Pitch"
             r" & Yaw \\", r"\midrule"]
    for i, (f, m, r) in enumerate(rows):
        if i and rows[i - 1][0] != f:
            lines.append(r"\midrule")
        vals = [r[c] for c in ["pn", "pe", "pd", "p3", "vn", "ve", "vd", "v3",
                               "roll", "pitch", "yaw"]]
        lines.append(f"{f} & {m} & " + " & ".join(f"{v:.2f}" for v in vals)
                     + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    with open(f"{paper}/tables/bledar_plus_rmse_table.tex", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\nWrote {paper}/tables/bledar_plus_rmse_table.tex")


if __name__ == "__main__":
    main()
