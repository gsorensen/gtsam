#!/usr/bin/env python3
"""BLEDAR with PARS aiding: LaTeX table of the position RMSE against RTK after
the handover from GNSS, for the four filters (SE(3)/SE_2(3) x CB/GM).

Same format as the GNSS table (bledar_rmse_table.tex): RMSE columns, then the
improvement in % over SE(3)+CB (GM, SE_2(3), SE_2(3)+GM) and SE(3) -> SE_2(3)
for GM, then the filter with the lowest RMSE. Green = better, red = worse.

Usage:
  bledar_pars_table.py <results dir with bledar_{cb,gm}[_se23].csv> <out .tex>
                       [switch time, s (default 400)]
"""
import sys

import numpy as np
import pandas as pd

COMBOS = [("SE(3)+CB", "bledar_cb"), ("SE(3)+GM", "bledar_gm"),
          ("SE$_2$(3)+CB", "bledar_cb_se23"), ("SE$_2$(3)+GM", "bledar_gm_se23")]
ROWS = [("Position [m]", ["pos_err_n", "pos_err_e", "pos_err_d"]),
        ("Position N [m]", ["pos_err_n"]), ("Position E [m]", ["pos_err_e"]),
        ("Position D [m]", ["pos_err_d"])]


def pct(v):
    colour = "green!55!black" if v > 0 else "red"
    return rf"\textcolor{{{colour}}}{{{v:.2f}}}"


def main():
    res, out = sys.argv[1], sys.argv[2]
    t_sw = float(sys.argv[3]) if len(sys.argv) > 3 else 400.0
    rmse = {}
    for lbl, name in COMBOS:
        df = pd.read_csv(f"{res}/{name}.csv")
        df = df[df.t >= t_sw]
        for row, cols in ROWS:
            e = df[cols].to_numpy()
            rmse[(lbl, row)] = np.sqrt(np.mean(np.sum(e ** 2, axis=1)))
    lines = [
        r"% Requires \usepackage{booktabs} and \usepackage{xcolor}.",
        r"\begin{table*}[!t]",
        r"\renewcommand{\arraystretch}{1.2}",
        r"\caption{BLEDAR multirotor flight with PARS aiding after the handover "
        rf"from GNSS at {t_sw:.0f}\,s: position RMSE against RTK after the "
        r"handover, and relative improvement over SE(3)+CB. Default setup: "
        r"local gravity, static and in-flight bias calibration, GNSS $\sigma$ "
        r"0.5/1.0\,m before the handover, Geman--McClure kernel on the PARS "
        r"measurements.}",
        r"\label{tab:rmse_bledar_pars_position}",
        r"\centering",
        r"\begin{tabular}{lcccc|ccccl}",
        r"\toprule",
        r" & \multicolumn{4}{c}{RMSE} & \multicolumn{4}{|c}{\% Improvement} &  \\",
        r"\cmidrule(lr){2-5} \cmidrule(lr){6-9}",
        r"Substate & SE(3)+CB & SE(3)+GM & SE$_2$(3)+CB & SE$_2$(3)+GM & GM & "
        r"SE$_2$(3) & SE$_2$(3)+GM & SE(3)$\rightarrow$SE$_2$(3) GM & Lowest RMSE \\",
        r"\midrule",
    ]
    for row, _ in ROWS:
        v = [rmse[(lbl, row)] for lbl, _ in COMBOS]
        p = [(v[0] - v[1]) / v[0] * 100, (v[0] - v[2]) / v[0] * 100,
             (v[0] - v[3]) / v[0] * 100, (v[1] - v[3]) / v[1] * 100]
        best = COMBOS[int(np.argmin(v))][0]
        lines.append(f"{row} & " + " & ".join(f"{x:.3f}" for x in v) + " & "
                     + " & ".join(pct(x) for x in p) + f" & {best} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table*}"]
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
