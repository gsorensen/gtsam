#!/usr/bin/env python3
"""Sim 1 two-column NEES table, unknown heading.

  sim1_nees_wide_table.py <nees_time.tsv> <table dir>

Reads the mean NEES series from paper_sims.py and writes sim1_nees_wide.tex.
For each phase and state: the mean NEES and, in parentheses, the percentage of
samples above the upper 95 % bound of the mean NEES. A phase mean alone hides
short spikes. A filter with no lag (the EKFs; the same series in each lag
panel) has one row after the lag blocks, not in the bold comparison.
"""
import sys

import pandas as pd
from scipy.stats import chi2

from paper_sims import (SIM1_FILTERS, SIM1_NOLAG_TEX, SIM1_PHASES,
                        SIM1_PHASE_TEX, mark, nolag_caption, phase_header,
                        table_env, write_tex)

COLS = [(q, ph) for ph in SIM1_PHASES for q in ("Att", "Vel", "Pos")]
NO_LAG = list(SIM1_NOLAG_TEX)


def cells_of(P, name, upper):
    """Mean NEES and percentage above the bound of one filter, for COLS."""
    means, above = [], []
    for q, ph in COLS:
        a, b = SIM1_PHASES[ph]
        y = P[(P.line == name) & (P.block == q) & (P.t >= a) & (P.t < b)].nees
        means.append(y.mean())
        above.append(100.0 * (y > upper).mean())
    return means, above


def main():
    T = pd.read_csv(sys.argv[1], sep="\t")
    T = T[T.panel.str.startswith("Unknown heading")]
    R = int(T.runs.max())
    upper = chi2.ppf(0.975, 3 * R) / R
    lags = sorted(T.panel.str.extract(r"lag (\S+) s")[0].unique(), key=float)
    n_col = 2 + len(COLS)
    body = []
    present = set(T.line)
    names = [x for x in SIM1_FILTERS.values() if x in present and x not in NO_LAG]
    for li, lag in enumerate(lags):
        P = T[T.panel == f"Unknown heading, lag {lag} s"]
        means, above = zip(*[cells_of(P, name, upper) for name in names])
        marked = mark(means, ["{:.2f}"] * len(COLS), "nees")
        for fi, name in enumerate(names):
            lag_cell = r"\multirow{%d}{*}{%s}" % (len(names), lag) if fi == 0 else ""
            cells = [f"{m} ({x:.1f})" for m, x in zip(marked[fi], above[fi])]
            body.append(" & ".join([lag_cell, name] + cells) + r" \\")
        if li < len(lags) - 1:
            body.append(r"\cmidrule(lr){1-%d}" % n_col)
    P = T[T.panel == f"Unknown heading, lag {lags[0]} s"]
    nolag = [x for x in NO_LAG if x in present]
    if nolag:
        body.append(r"\cmidrule(lr){1-%d}" % n_col)
    for name in nolag:
        means, above = cells_of(P, name, upper)
        cells = [f"{m:.2f} ({x:.1f})" for m, x in zip(means, above)]
        body.append(" & ".join(["--", name] + cells) + r" \\")
    header = phase_header(COLS, SIM1_PHASE_TEX, ["Lag [s]", "Filter"], units=False)
    cap = (f"Sim~1, unknown heading ($\\sigma_\\psi = 90^\\circ$): mean NEES (full "
           f"$3\\times3$ covariance, expected 3) for each phase and, in parentheses, "
           f"the percentage of samples above the upper 95~\\% bound ({upper:.2f}), "
           f"$N = {R}$ runs. GTSAM: stock GTSAM~4.3 SE(3); Brossard: "
           f"SE$_2$(3) with the simple increment; Ours and Van Loan: SE$_2$(3) with "
           f"the full increment"
           + nolag_caption(present)
           + ". Bold: the mean closest to 3 for each lag.")
    tex = table_env(cap, "tab:sim1_nees_wide", "ll" + "c" * len(COLS), header, body)
    write_tex(sys.argv[2], "sim1_nees_wide.tex", tex.replace("{table}", "{table*}"))


if __name__ == "__main__":
    main()
