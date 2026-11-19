#!/usr/bin/env python3
"""DOP of the locator geometry along the RTK drone trajectory.

For each flight (RTK positions, carrier fixed):
  - multilateration (CS reflectors = UWB anchors, the five positions of the
    flight's setup): H rows = unit vectors anchor -> drone (ranges, no clock),
    Q = (H^T H)^-1, HDOP = sqrt(Q_NN + Q_EE), VDOP = sqrt(Q_DD), PDOP;
  - DF+CS (one locator at the ground station): rows d range/dp, d az/dp,
    d el/dp (radio frame of the factors, R_rn), weighted with
    W = diag(1, (s_cs/s_az)^2, (s_cs/s_el)^2), so the position std of one
    epoch is DOP * s_cs.
Writes <paper dir>/figures/bledar_plus_f<F>_dop.pdf.

Usage: plot_bledar_plus_dop.py <data root> <paper dir> <cases>
  cases: comma-separated F:t0:t_handover:t1:s_az_deg:s_el_deg:s_cs
"""
import os
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"],
                     "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
                     "font.size": 8, "axes.grid": True, "grid.alpha": 0.3})


def dops(Q):
    return (np.sqrt(Q[0, 0] + Q[1, 1]), np.sqrt(Q[2, 2]), np.sqrt(np.trace(Q)))


def main():
    data, paper, cases = sys.argv[1:4]
    os.makedirs(f"{paper}/figures", exist_ok=True)
    for case in cases.split(","):
        f, t0, tho, t1, s_az, s_el, s_cs = case.split(":")
        t0, tho, t1 = float(t0), float(tho), float(t1)
        s_az, s_el, s_cs = np.deg2rad(float(s_az)), np.deg2rad(float(s_el)), float(s_cs)
        g = pd.read_csv(f"{data}/f{f}/gnss.csv")
        g = g[(g.carr == 2) & (g.time >= t0) & (g.time <= t1)]
        anchors = pd.read_csv(f"{data}/f{f}/anchors.csv")[["n", "e", "d"]].to_numpy()
        radio = pd.read_csv(f"{data}/f{f}/radio.csv").to_numpy()[0]
        t_rn, R_rn = radio[:3], radio[3:].reshape(3, 3)
        W = np.diag([1.0, (s_cs / s_az) ** 2, (s_cs / s_el) ** 2])
        ml, dc = [], []
        for p in g[["n", "e", "d"]].to_numpy():
            u = p - anchors
            H = u / np.linalg.norm(u, axis=1, keepdims=True)
            ml.append(dops(np.linalg.inv(H.T @ H)))
            v = R_rn.T @ (p - t_rn)  # radio frame
            r, rh = np.linalg.norm(v), np.hypot(v[0], v[1])
            J = np.vstack([v / r,
                           np.array([-v[1], v[0], 0.0]) / rh ** 2,
                           np.array([v[0] * v[2] / rh, v[1] * v[2] / rh, -rh]) / r ** 2])
            Hn = J @ R_rn.T  # d/dp in NED
            dc.append(dops(np.linalg.inv(Hn.T @ W @ Hn)))
        ml, dc = np.array(ml), np.array(dc)
        t = g.time.to_numpy()
        rng = np.linalg.norm(g[["n", "e", "d"]].to_numpy() - t_rn, axis=1)

        fig, axs = plt.subplots(3, 1, figsize=(7.2, 5.4), sharex=True)
        for ax, D, ttl in [(axs[0], ml, "Multilateration (5 locators: CS reflectors = UWB anchors)"),
                           (axs[1], dc, "DF+CS at the ground station, weighted "
                            rf"($\sigma_{{az}}$ {np.rad2deg(s_az):.2f}$^\circ$, "
                            rf"$\sigma_{{el}}$ {np.rad2deg(s_el):.2f}$^\circ$, "
                            rf"$\sigma_{{CS}}$ {s_cs:.2f} m)")]:
            for k, (lbl, col) in enumerate([("HDOP", "#0072b2"), ("VDOP", "#d55e00"),
                                            ("PDOP", "k")]):
                ax.semilogy(t, D[:, k], lw=0.8, color=col, label=lbl)
            ax.axvline(tho, color="k", ls="--", lw=0.6)
            ax.set_title(ttl, fontsize=7)
            ax.set_ylabel("DOP")
            ax.legend(loc="upper right", fontsize=6, ncol=3)
        axs[2].plot(t, rng, color="k", lw=0.8, label="range to ground station")
        axs[2].plot(t, -g.d, color="#009e73", lw=0.8, label="height above UWB 1")
        axs[2].axvline(tho, color="k", ls="--", lw=0.6)
        axs[2].set_ylabel("[m]")
        axs[2].set_xlabel("TOV [s]")
        axs[2].legend(loc="upper right", fontsize=6, ncol=2)
        fig.suptitle(f"Flight {f}: DOP along the RTK trajectory (handover at {tho:.0f} s)",
                     fontsize=9)
        fig.tight_layout()
        fig.savefig(f"{paper}/figures/bledar_plus_f{f}_dop.pdf")
        plt.close(fig)
        a = t >= tho
        print(f"Flight {f} after handover: multilateration PDOP median "
              f"{np.median(ml[a, 2]):.2f} (HDOP {np.median(ml[a, 0]):.2f}, VDOP "
              f"{np.median(ml[a, 1]):.2f}); DF+CS PDOP median {np.median(dc[a, 2]):.2f} "
              f"(HDOP {np.median(dc[a, 0]):.2f}, VDOP {np.median(dc[a, 1]):.2f})")


if __name__ == "__main__":
    main()
