#!/usr/bin/env python3
"""Compact LaTeX tables for the paper (Sim 1 and Sim 2).

Usage:
  paper_tables.py sim1 <rmse_summary.tsv> <out.tex> [bias]
      Sim 1 (take-off, MEMS IMU): attitude, velocity and position RMSE in the
      take-off and flight phases, for each heading prior, lag and pose. One
      bias model (default cb).
  paper_tables.py sim2 <rmse_longrange.tsv> <consistency.txt> <out.tex> [pose]
      Sim 2 (long-range, ECEF): CB against GM in the GNSS outages; RMSE, error
      at the end of each outage and NEES. One pose (default SE23).
"""
import sys

import numpy as np
import pandas as pd

G0 = 9.80665
POSE_TEX = {"SE3": "SE(3)", "SE23": "SE$_2$(3)"}


def sim1(summary, out, bias="cb"):
    df = pd.read_csv(summary, sep="\t")
    df = df[df.bias == bias]
    heading = {"2,2,2": r"Known ($\sigma_\psi = 2^\circ$)",
               "2,2,90": r"Unknown ($\sigma_\psi = 90^\circ$)"}
    phases = ["takeoff", "flight"]
    cols = ["Att", "Vel", "Pos"]
    fmt = {"Att": "{:.3f}", "Vel": "{:.3f}", "Pos": "{:.2f}"}
    lines = []
    for init in heading:
        lags = sorted(df[df.init == init].lag.unique())
        lines.append(r"\multicolumn{8}{l}{\textit{%s}} \\" % heading[init])
        for lag in lags:
            sub = df[(df.init == init) & (df.lag == lag)]
            vals = {p: {ph: sub[(sub.pose == p) & (sub.phase == ph)].iloc[0]
                        for ph in phases} for p in ["SE3", "SE23"]}
            for i, pose in enumerate(["SE3", "SE23"]):
                cells = []
                for ph in phases:
                    for c in cols:
                        v = vals[pose][ph][c]
                        o = vals["SE23" if pose == "SE3" else "SE3"][ph][c]
                        s = fmt[c].format(v)
                        # Bold the lower value of the pair if it differs in print.
                        if s != fmt[c].format(o) and v < o:
                            s = r"\textbf{%s}" % s
                        cells.append(s)
                lag_cell = r"\multirow{2}{*}{%g}" % lag if i == 0 else ""
                lines.append(" & ".join([lag_cell, POSE_TEX[pose]] + cells) + r" \\")
            if lag != lags[-1]:
                lines.append(r"\cmidrule(lr){1-8}")
        if init != list(heading)[-1]:
            lines.append(r"\midrule")
    runs = int(df.runs.iloc[0])
    tex = r"""%% Requires \usepackage{booktabs} and \usepackage{multirow}.
\begin{table}[!t]
\renewcommand{\arraystretch}{1.1}
\setlength{\tabcolsep}{4pt}
\caption{Sim~1, take-off with a MEMS IMU: RMSE of attitude [deg], velocity [m/s] and position [m] in the take-off (0--80~s) and flight (80--600~s) phases, %s bias, $N = %d$ Monte Carlo runs. Bold: the lower value of SE(3) and SE$_2$(3).}
\label{tab:sim1_rmse}
\centering
\begin{tabular}{llcccccc}
\toprule
 & & \multicolumn{3}{c}{Take-off} & \multicolumn{3}{c}{Flight} \\
\cmidrule(lr){3-5} \cmidrule(lr){6-8}
Lag [s] & Group & Att. & Vel. & Pos. & Att. & Vel. & Pos. \\
\midrule
%s
\bottomrule
\end{tabular}
\end{table}
""" % (bias.upper(), runs, "\n".join(lines))
    open(out, "w").write(tex)


def read_blocks(path):
    """Sections '# Name' of whitespace-aligned tables, keyed by name."""
    blocks, name, rows = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith("#"):
            name, rows = line[1:].strip(), []
            blocks[name] = rows
        elif line and name:
            rows.append(line.split())
    return {k: pd.DataFrame(v[1:], columns=v[0]) for k, v in blocks.items() if v}


def read_nees(path, pose):
    """Mean NEES in the outages (pos, vel, att) for CB and GM."""
    nees = {}
    for line in open(path):
        f = line.split()
        if len(f) > 12 and f[0] == pose:
            nees[f[1].lower()] = [float(f[5]), float(f[8]), float(f[11])]
    return nees


def sim2(rmse, consistency, out, pose="SE23"):
    B = read_blocks(rmse)

    def get(block, bias, col):
        d = B[block]
        return float(d[(d.Pose == pose) & (d.Bias == bias)][col].iloc[0])

    rows = [("Horizontal position [m]", "Outage", "PosH", 1, "{:.1f}"),
            ("Vertical position [m]", "Outage", "PosV", 1, "{:.1f}"),
            ("Velocity [m/s]", "Outage", "Vel", 1, "{:.3f}"),
            ("Attitude [deg]", "Outage", "Att", np.degrees(1), "{:.4f}"),
            ("Acc. bias [mg]", "Outage", "AccB", 1e3 / G0, "{:.3f}"),
            ("Gyro bias [deg/h]", "Outage", "GyrB", np.degrees(1) * 3600, "{:.3f}")]
    end = [("60~s outage", "Out1"), ("120~s outage", "Out2"),
           ("300~s outage", "Out3"), ("600~s outage", "Out4")]

    def line(label, cb, gm, fmt):
        return r"%s & %s & %s & $%+.1f$ \\" % (
            label, fmt.format(cb), fmt.format(gm), 100 * (gm / cb - 1))

    lines = [r"\multicolumn{4}{l}{\textit{RMSE in the GNSS outages}} \\"]
    for label, blk, col, scale, fmt in rows:
        lines.append(line(label, scale * get(blk, "CB", col),
                          scale * get(blk, "GM", col), fmt))
    lines += [r"\midrule",
              r"\multicolumn{4}{l}{\textit{Hor./vert. position error at the outage end [m]}} \\"]
    for label, col in end:
        h = [get("PosEndH", b, col) for b in ("CB", "GM")]
        v = [get("PosEndV", b, col) for b in ("CB", "GM")]
        lines.append(r"%s & %.1f / %.1f & %.1f / %.1f & $%+.1f$ / $%+.1f$ \\" % (
            label, h[0], v[0], h[1], v[1],
            100 * (h[1] / h[0] - 1), 100 * (v[1] / v[0] - 1)))
    nees = read_nees(consistency, pose)
    lines += [r"\midrule",
              r"\multicolumn{4}{l}{\textit{Mean NEES in the outages (expected 3)}} \\",
              r"Pos. / vel. / att. & %s & %s & \\" % tuple(
                  " / ".join("%.1f" % x for x in nees[b]) for b in ("cb", "gm"))]
    runs = int(B["Outage"].Runs.iloc[0])
    tex = r"""%% Requires \usepackage{booktabs}.
\begin{table}[!t]
\renewcommand{\arraystretch}{1.1}
\setlength{\tabcolsep}{4pt}
\caption{Sim~2, long-range flight in ECEF with a FOG IMU and four GNSS outages: CB against GM bias model, %s, $N = %d$ Monte Carlo runs. Change: GM relative to CB.}
\label{tab:sim2_gm_cb}
\centering
\begin{tabular}{lccc}
\toprule
 & CB & GM & Change [\%%] \\
\midrule
%s
\bottomrule
\end{tabular}
\end{table}
""" % (POSE_TEX[pose], runs, "\n".join(lines))
    open(out, "w").write(tex)


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    {"sim1": sim1, "sim2": sim2}[sys.argv[1]](*sys.argv[2:])
