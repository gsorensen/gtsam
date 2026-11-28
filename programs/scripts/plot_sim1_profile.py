"""Sim 1 flight profile for one column: height, roll and pitch, body-rate norm.
Same data and panels as the right side of sim1_path.pdf (plot_paths.py), with
no ground track.
Usage: plot_sim1_profile.py <clean takeoff_mems_01 CSV> <output PDF>
"""
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"text.usetex": True, "font.family": "serif",
                     "font.serif": ["Computer Modern Roman"], "font.size": 8,
                     "axes.grid": True, "grid.alpha": 0.3})
C = ["#0072b2", "#009e73"]
d = np.loadtxt(sys.argv[1], delimiter=",")
t, h, w = d[:, 23], -d[:, 3], np.linalg.norm(d[:, 14:17], axis=1)
qw, qx, qy, qz = d[:, 7:11].T
roll = np.degrees(np.arctan2(2 * (qy * qz + qw * qx), 1 - 2 * (qx * qx + qy * qy)))
pitch = np.degrees(-np.arcsin(np.clip(2 * (qx * qz - qw * qy), -1, 1)))

fig, ax = plt.subplots(3, 1, figsize=(3.45, 3.2), sharex=True)
for a in ax:
    a.axvspan(600, 630, color="0.25", alpha=0.18, lw=0)
ax[0].plot(t, h, color=C[0], lw=0.8)
ax[0].set_ylabel("Height [m]")
ax[1].plot(t, roll, color=C[0], lw=0.7, label="Roll")
ax[1].plot(t, pitch, color=C[1], lw=0.7, label="Pitch")
ax[1].set_ylabel("Angle [deg]")
ax[1].set_ylim(-70, 100)
ax[1].legend(fontsize=7, ncol=2, loc="upper center")
ax[2].plot(t, w, color=C[0], lw=0.7)
ax[2].set_ylabel(r"$\|\omega\|$ [rad/s]")
ax[2].set_xlabel("Time [s]")
ax[2].set_xlim(0, t[-1])
fig.align_ylabels(ax)
fig.tight_layout(pad=0.3, h_pad=0.4)
fig.savefig(sys.argv[2])
print(f"t_end {t[-1]:.1f} s, h {h.min():.1f}-{h.max():.1f} m, max |roll| "
      f"{np.abs(roll).max():.1f} deg, max |omega| {w.max():.2f} rad/s")
