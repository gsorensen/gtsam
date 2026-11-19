#!/usr/bin/env python3
"""Analysis, one-column LaTeX tables and NEES series of the paper sims.

  paper_sims.py sim1 <manifest.tsv> --out-dir DIR [--table-dir DIR]
                     [--exclude-runs 77,82]
      Sim 1 (run_sim1.sh): take-off with abrupt manoeuvres and a GNSS outage;
      filters x heading prior x lag. Manifest: filter, init, lag, bias, run,
      csv; lag '-' for a filter with no lag (the ESKF): it is drawn in the
      panel of each lag and has one table row for each heading prior.
      --exclude-runs: leave these runs out for all filters (for example the
      runs where a filter fails).
  paper_sims.py sim2 <manifest.tsv> --out-dir DIR [--table-dir DIR]
      Sim 2 (run_sim2.sh): long-range ECEF flight with four GNSS outages, one
      IMU factor across each; CB against GM. Manifest: run, pose, bias,
      method, csv (run_longrange_matrix.sh layout).

NEES: mean over the runs of e^T C^-1 e with the full 3x3 covariance of the
logged errors (attitude in Euler angles, velocity and position in NED;
expected 3). The bias NEES of Sim 2 is diagonal (sum of e_i^2 / sigma_i^2,
expected 3), as only the bias 3-sigma values are logged. RMSE: root of the
mean over runs and times of the squared error norm.

Output in --out-dir: rmse_summary.tsv, nees_summary.tsv and nees_time.tsv
(long format: panel, line, block, t, gnss, nees, runs; read by
matlab/plot_paper_nees_ml.m). With --table-dir: <sim>_rmse.tex and
<sim>_nees.tex. Edit the configuration below to change phases, columns or
labels.
"""
import argparse
import os
from collections import OrderedDict

import numpy as np
import pandas as pd

# ============================== Configuration ==============================
ERR = OrderedDict([
    ("Att", ["att_err_roll", "att_err_pitch", "att_err_yaw"]),
    ("Vel", ["vel_err_n", "vel_err_e", "vel_err_d"]),
    ("Pos", ["pos_err_n", "pos_err_e", "pos_err_d"]),
    ("AccB", ["acc_bias_err_x", "acc_bias_err_y", "acc_bias_err_z"]),
    ("GyrB", ["gyro_bias_err_x", "gyro_bias_err_y", "gyro_bias_err_z"]),
])
SIG3 = {"AccB": ["sig3_ab_x", "sig3_ab_y", "sig3_ab_z"],
        "GyrB": ["sig3_gb_x", "sig3_gb_y", "sig3_gb_z"]}
SCALE = {"Att": np.degrees(1.0), "Vel": 1.0, "Pos": 1.0,
         "AccB": 1000.0 / 9.81, "GyrB": np.degrees(1.0) * 3600.0}
UNIT = {"Att": "deg", "Vel": "m/s", "Pos": "m", "AccB": "mg", "GyrB": "deg/h"}
NAME = {"Att": "Att.", "Vel": "Vel.", "Pos": "Pos.", "AccB": "Acc.\\ bias",
        "GyrB": "Gyro bias"}
FMT = {"Att": "{:.3f}", "Vel": "{:.3f}", "Pos": "{:.2f}", "AccB": "{:.3f}",
       "GyrB": "{:.3f}"}

# Sim 1
SIM1_PHASES = OrderedDict([("takeoff", (0, 80)), ("flight", (80, 600)),
                           ("outage", (600, 630))])
SIM1_PHASE_TEX = {"takeoff": "Take-off", "flight": "Flight", "outage": "Outage"}
SIM1_FILTERS = OrderedDict([("gtsam", "GTSAM"), ("brossard", "Brossard"),
                            ("ours", "Ours"), ("vanloan", "Van Loan"),
                            ("eskf", "ESKF"), ("eskf_g", "ESKF-G"),
                            ("liekf", "LIEKF")])
# Caption text of the filters with no lag (lag '-' in the manifest).
SIM1_NOLAG_TEX = OrderedDict([
    ("ESKF", "multiplicative error-state Kalman filter"),
    ("ESKF-G", "the same errors in GTSAM with the full increment"),
    ("LIEKF", "left-invariant EKF with the full increment")])


def nolag_caption(names):
    """Caption clause for the filters with no lag among names."""
    items = [f"{k}: {v}" for k, v in SIM1_NOLAG_TEX.items() if k in names]
    return "; " + "; ".join(items) + " (no lag)" if items else ""
SIM1_INITS = OrderedDict([("2,2,2", r"Known heading ($\sigma_\psi = 2^\circ$)"),
                          ("2,2,90", r"Unknown heading ($\sigma_\psi = 90^\circ$)")])
# (quantity, phase) columns of the tables, in order
SIM1_RMSE_COLS = [("Att", "takeoff"), ("Att", "flight"), ("Vel", "flight"),
                  ("Vel", "outage"), ("Pos", "outage")]
SIM1_NEES_COLS = [("Att", "takeoff"), ("Att", "flight"), ("Vel", "flight"),
                  ("Vel", "outage"), ("Pos", "outage")]

# Sim 2
SIM2_BIASES = OrderedDict([("cb", "CB"), ("gm", "GM")])
# Methods (manifest column 4) and their labels; with more than one method the
# tables and series compare the methods for each bias model.
SIM2_METHODS = OrderedDict([("Our-full", "Ours"), ("Brossard-simple", "Brossard"),
                            ("ESKF", "ESKF")])
SIM2_RMSE_ROWS = [("AccB", "all"), ("GyrB", "all"), ("Att", "outage"),
                  ("Vel", "outage"), ("Pos", "outage")]
SIM2_NEES_BLOCKS = ["Att", "Vel", "Pos", "AccB", "GyrB"]
# ===========================================================================


def upper_cov(df, blk):
    """Full 3x3 covariances (n x 3 x 3) from the cov_<blk>_ij columns."""
    u = df[[f"cov_{blk.lower()}_{c}" for c in
            ("00", "01", "02", "11", "12", "22")]].to_numpy()
    C = np.empty((len(df), 3, 3))
    C[:, 0, 0], C[:, 0, 1], C[:, 0, 2] = u[:, 0], u[:, 1], u[:, 2]
    C[:, 1, 1], C[:, 1, 2], C[:, 2, 2] = u[:, 3], u[:, 4], u[:, 5]
    C[:, 1, 0], C[:, 2, 0], C[:, 2, 1] = u[:, 1], u[:, 2], u[:, 4]
    return C


def nees(df, blk):
    """NEES of one run (n): full 3x3 for Att/Vel/Pos, diagonal for biases."""
    e = df[ERR[blk]].to_numpy()
    out = np.full(len(df), np.nan)
    if blk in SIG3:
        s2 = (df[SIG3[blk]].to_numpy() / 3.0) ** 2
        ok = np.all(s2 > 0, axis=1)
        out[ok] = (e[ok] ** 2 / s2[ok]).sum(axis=1)
        return out
    C = upper_cov(df, blk)
    ok = np.all(np.diagonal(C, axis1=1, axis2=2) > 0, axis=1)
    out[ok] = np.einsum("ni,ni->n", e[ok],
                        np.linalg.solve(C[ok], e[ok][..., None])[..., 0])
    return out


def rmse(dfs, blk, mask):
    return SCALE[blk] * np.sqrt(np.mean(
        [(d[ERR[blk]].to_numpy()[mask] ** 2).sum(axis=1).mean() for d in dfs]))


def outage_spans(gnss):
    """(i0, i1) index pairs of the gnss == 0 segments (i1 inclusive)."""
    x = np.r_[0, (gnss == 0).astype(int), 0]
    d = np.diff(x)
    return list(zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1))


def table_env(caption, label, colspec, header, body):
    return "\n".join([
        r"% Requires \usepackage{booktabs} and \usepackage{multirow}.",
        r"\begin{table}[!t]", r"\centering", r"\footnotesize",
        r"\setlength{\tabcolsep}{3pt}",
        r"\caption{%s}" % caption, r"\label{%s}" % label,
        r"\begin{tabular}{%s}" % colspec, r"\toprule", *header, r"\midrule",
        *body, r"\bottomrule", r"\end{tabular}", r"\end{table}", ""])


def phase_header(cols, phase_tex, first, units=True):
    """Two header rows: phase groups (with cmidrules) and quantity [unit]
    (quantity only with units=False)."""
    groups, i = [], 0
    while i < len(cols):
        j = i
        while j + 1 < len(cols) and cols[j + 1][1] == cols[i][1]:
            j += 1
        groups.append((cols[i][1], i, j))
        i = j + 1
    n0 = len(first)
    top = " & " * n0 + " & ".join(
        r"\multicolumn{%d}{c}{%s}" % (j - i + 1, phase_tex[p]) for p, i, j in groups)
    rules = " ".join(r"\cmidrule(lr){%d-%d}" % (n0 + i + 1, n0 + j + 1)
                     for _, i, j in groups)
    sub = " & ".join(first + [r"%s [%s]" % (NAME[q], UNIT[q]) if units else NAME[q]
                              for q, _ in cols])
    return [top + r" \\", rules, sub + r" \\"]


def mark(vals, fmts, best):
    """Bold the best printed value of each column (best: 'min' or 'nees'),
    and every value that prints the same; nothing if all print the same."""
    out = [[f.format(v) for v, f in zip(row, fmts)] for row in vals]
    a = np.array(vals, dtype=float)
    for c in range(a.shape[1]):
        score = a[:, c] if best == "min" else np.abs(a[:, c] - 3.0)
        if np.all(np.isnan(score)):
            continue
        s = out[int(np.nanargmin(score))][c]
        if all(o[c] == s for o in out):
            continue
        for o in out:
            if o[c] == s:
                o[c] = r"\textbf{%s}" % s
    return out


# ================================= Sim 1 =================================
def sim1(args):
    m = pd.read_csv(args.manifest, sep="\t", header=None, dtype=str,
                    names=["filter", "init", "lag", "bias", "run", "csv"])
    if args.exclude_runs:
        m = m[~m.run.astype(int).isin(int(x) for x in args.exclude_runs.split(","))]
    lags = sorted((x for x in m.lag.unique() if x != "-"), key=float)
    rmse_rows, nees_rows, series = [], [], []
    for (filt, init, lag), g in m.groupby(["filter", "init", "lag"], sort=False):
        dfs = [pd.read_csv(c) for c in g.csv]
        t = dfs[0]["t"].to_numpy()
        gnss = dfs[0]["gnss"].to_numpy()
        R = len(dfs)
        head = "Unknown" if init == "2,2,90" else "Known"
        panels = [f"{head} heading, lag {x} s" for x in (lags if lag == "-" else [lag])]
        lag_v = np.nan if lag == "-" else float(lag)
        for ph, (a, b) in SIM1_PHASES.items():
            w = (t >= a) & (t < b)
            rmse_rows.append(dict(filter=filt, init=init, lag=lag_v, phase=ph,
                                  runs=R, **{k: rmse(dfs, k, w) for k in ERR}))
        for blk in ("Att", "Vel", "Pos"):
            N = np.stack([nees(d, blk) for d in dfs])
            for ph, (a, b) in SIM1_PHASES.items():
                w = (t >= a) & (t < b)
                nees_rows.append(dict(filter=filt, init=init, lag=lag_v,
                                      phase=ph, block=blk, runs=R,
                                      NEES=np.nanmean(N[:, w])))
            for panel in panels:
                series.append(pd.DataFrame(dict(
                    panel=panel, line=SIM1_FILTERS.get(filt, filt), block=blk,
                    t=t, gnss=gnss, nees=np.nanmean(N, axis=0), runs=R)))
    write_common(args, rmse_rows, nees_rows, series)
    if args.table_dir:
        r = pd.DataFrame(rmse_rows)
        n = pd.DataFrame(nees_rows)
        R = int(r.runs.max())
        for kind, cols in (("rmse", SIM1_RMSE_COLS), ("nees", SIM1_NEES_COLS)):
            body = []
            for ii, (init, itex) in enumerate(SIM1_INITS.items()):
                if init not in set(m.init):
                    continue
                if ii:
                    body.append(r"\midrule")
                body.append(r"\multicolumn{%d}{l}{\textit{%s}} \\" % (2 + len(cols), itex))
                fmts = [FMT[q] if kind == "rmse" else "{:.2f}" for q, _ in cols]

                def value(f, lag, q, ph):
                    at = r.lag.isna() if lag == "-" else r.lag == float(lag)
                    if kind == "rmse":
                        s = r[(r["filter"] == f) & (r.init == init) & at & (r.phase == ph)]
                        return s[q].iloc[0]
                    at = n.lag.isna() if lag == "-" else n.lag == float(lag)
                    s = n[(n["filter"] == f) & (n.init == init) & at &
                          (n.phase == ph) & (n.block == q)]
                    return s.NEES.iloc[0]

                for li, lag in enumerate(lags):
                    filts = [f for f in SIM1_FILTERS
                             if ((m["filter"] == f) & (m.lag == lag)).any()]
                    vals = [[value(f, lag, q, ph) for q, ph in cols] for f in filts]
                    cells = mark(vals, fmts, "min" if kind == "rmse" else "nees")
                    for fi, f in enumerate(filts):
                        lag_cell = (r"\multirow{%d}{*}{%s}" % (len(filts), lag)
                                    if fi == 0 else "")
                        body.append(" & ".join([lag_cell, SIM1_FILTERS[f]] + cells[fi]) + r" \\")
                    if li < len(lags) - 1:
                        body.append(r"\cmidrule(lr){1-%d}" % (2 + len(cols)))
                # Filters with no lag: one row each, not in the bold comparison.
                nolag = [f for f in SIM1_FILTERS
                         if ((m["filter"] == f) & (m.lag == "-") & (m.init == init)).any()]
                if nolag:
                    body.append(r"\cmidrule(lr){1-%d}" % (2 + len(cols)))
                for f in nolag:
                    cells = [fm.format(value(f, "-", q, ph))
                             for fm, (q, ph) in zip(fmts, cols)]
                    body.append(" & ".join(["--", SIM1_FILTERS[f]] + cells) + r" \\")
            header = phase_header(cols, SIM1_PHASE_TEX, ["Lag [s]", "Filter"],
                                  units=kind == "rmse")
            what = ("RMSE" if kind == "rmse" else
                    "mean NEES (full $3\\times3$ covariance, expected 3)")
            best = "lowest value" if kind == "rmse" else "value closest to 3"
            cap = (f"Sim~1, take-off with abrupt manoeuvres and a 30~s GNSS outage "
                   f"with an abrupt S-turn: {what} for each phase, $N = {R}$ runs. "
                   f"GTSAM: stock GTSAM~4.3 SE(3); Brossard: SE$_2$(3) with the "
                   f"simple increment; Ours and Van Loan: SE$_2$(3) with the full "
                   f"increment"
                   + nolag_caption({SIM1_FILTERS.get(f, f)
                                    for f in m[m.lag == "-"]["filter"]})
                   + f". Bold: the {best} for each prior and lag.")
            tex = table_env(cap, f"tab:sim1_{kind}", "ll" + "c" * len(cols),
                            header, body)
            write_tex(args.table_dir, f"sim1_{kind}.tex", tex)


# ================================= Sim 2 =================================
def sim2(args):
    m = pd.read_csv(args.manifest, sep="\t", header=None, dtype=str,
                    names=["run", "pose", "bias", "method", "csv"])
    m = m[m.pose == "SE23"]
    multi = m.method.nunique() > 1
    rmse_rows, nees_rows, series, ends = [], [], [], {}
    for (method, bias), g in m.groupby(["method", "bias"], sort=False):
        dfs = [pd.read_csv(c) for c in g.csv]
        t = dfs[0]["t"].to_numpy()
        gnss = dfs[0]["gnss"].to_numpy()
        spans = outage_spans(gnss)
        R = len(dfs)
        out = gnss == 0
        for ph, w in (("all", np.ones_like(out)), ("aided", ~out), ("outage", out)):
            rmse_rows.append(dict(method=method, bias=bias, phase=ph, runs=R,
                                  **{k: rmse(dfs, k, w) for k in ERR}))
        # Position error at the end of each outage, RMS over the runs.
        ends[(method, bias)] = [np.sqrt(np.mean([np.sum(d[ERR["Pos"]].to_numpy()[i1] ** 2)
                                       for d in dfs])) for _, i1 in spans]
        for blk in SIM2_NEES_BLOCKS:
            N = np.stack([nees(d, blk) for d in dfs])
            phases = [("aided", ~out)] + [
                (f"O{k + 1}", (np.arange(len(t)) >= i0) & (np.arange(len(t)) <= i1))
                for k, (i0, i1) in enumerate(spans)]
            for ph, w in phases:
                nees_rows.append(dict(method=method, bias=bias, phase=ph, block=blk,
                                      runs=R, NEES=np.nanmean(N[:, w])))
            # One method: one panel, a line for each bias model; more
            # methods: a panel for each bias model, a line for each method.
            panel, line = (SIM2_BIASES.get(bias, bias), SIM2_METHODS.get(method, method)) \
                if multi else ("Sim 2", SIM2_BIASES.get(bias, bias))
            series.append(pd.DataFrame(dict(
                panel=panel, line=line, block=blk, t=t,
                gnss=gnss, nees=np.nanmean(N, axis=0), runs=R)))
    durs = [t[i1] - t[i0 - 1] for i0, i1 in spans]
    write_common(args, rmse_rows, nees_rows, series)
    if not args.table_dir:
        return
    r = pd.DataFrame(rmse_rows)
    n = pd.DataFrame(nees_rows)
    R = int(r.runs.max())
    biases = [b for b in SIM2_BIASES if b in set(m.bias)]
    if multi:
        sim2_method_tables(args, m, r, n, ends, biases, spans, durs, R)
        return
    ends = {b: e for (_, b), e in ends.items()}
    # RMSE: rows = quantity, columns = bias models and the GM gain.
    body = []
    rows = [(NAME[q] + (" (outages)" if ph == "outage" else ""), UNIT[q], FMT[q],
             [r[(r.bias == b) & (r.phase == ph)][q].iloc[0] for b in biases])
            for q, ph in SIM2_RMSE_ROWS]
    rows += [(f"Pos.\\ end O{k + 1} ({d:.0f}~s)", "m", "{:.1f}",
              [ends[b][k] for b in biases]) for k, d in enumerate(durs)]
    for name, unit, fmt, v in rows:
        cells = [fmt.format(x) for x in v]
        if len(v) == 2:
            cells.append(f"{100.0 * (v[0] - v[1]) / v[0]:+.1f}")
        body.append(" & ".join([f"{name} [{unit}]"] + cells) + r" \\")
    header = [" & ".join(["RMSE"] + [SIM2_BIASES[b] for b in biases] +
                         (["GM gain [\\%]"] if len(biases) == 2 else [])) + r" \\"]
    cap = (f"Sim~2, long-range ECEF flight with a FOG IMU, SE$_2$(3) with the full "
           f"increment, one IMU factor across each GNSS outage: RMSE of the bias "
           f"and navigation states and the position error at the end of each "
           f"outage (RMS over $N = {R}$ runs). GM gain: reduction of GM against CB.")
    write_tex(args.table_dir, "sim2_rmse.tex",
              table_env(cap, "tab:sim2_rmse", "l" + "c" * (len(header[0].split("&")) - 1),
                        header, body))
    # NEES: rows = block x bias, columns = aided flight and each outage.
    phases = ["aided"] + [f"O{k + 1}" for k in range(len(spans))]
    ptex = ["Aided"] + [f"O{k + 1} ({d:.0f}~s)" for k, d in enumerate(durs)]
    body = []
    for bi, blk in enumerate(SIM2_NEES_BLOCKS):
        if bi:
            body.append(r"\cmidrule(lr){1-%d}" % (2 + len(phases)))
        vals = [[n[(n.bias == b) & (n.block == blk) & (n.phase == ph)].NEES.iloc[0]
                 for ph in phases] for b in biases]
        cells = mark(vals, ["{:.2f}"] * len(phases), "nees")
        for k, b in enumerate(biases):
            first = (r"\multirow{%d}{*}{%s}" % (len(biases), NAME[blk])
                     if k == 0 else "")
            body.append(" & ".join([first, SIM2_BIASES[b]] + cells[k]) + r" \\")
    header = [" & ".join(["State", "Bias"] + ptex) + r" \\"]
    cap = (f"Sim~2: mean NEES (expected 3) in the aided flight and in each GNSS "
           f"outage, $N = {R}$ runs; full $3\\times3$ covariance for attitude, "
           f"velocity and position, diagonal for the biases. Bold: the value "
           f"closest to 3.")
    write_tex(args.table_dir, "sim2_nees.tex",
              table_env(cap, "tab:sim2_nees", "ll" + "c" * len(phases), header, body))


def sim2_method_tables(args, m, r, n, ends, biases, spans, durs, R):
    """Sim 2 tables (two columns wide) that compare the methods for each bias
    model: RMSE (rows = quantity) and NEES (rows = state x method), with a
    column group for each bias model."""
    methods = [x for x in SIM2_METHODS if x in set(m.method)]
    labels = [SIM2_METHODS[x] for x in methods]
    nm = len(methods)
    group = lambda first, n_sub: (
        " & " * first + " & ".join(r"\multicolumn{%d}{c}{%s}" % (n_sub, SIM2_BIASES[b])
                                   for b in biases) + r" \\",
        " ".join(r"\cmidrule(lr){%d-%d}" % (first + 1 + k * n_sub, first + (k + 1) * n_sub)
                 for k in range(len(biases))))
    what = ("Ours: SE$_2$(3) with the full increment; Brossard: SE$_2$(3) with the "
            "simple increment (both one IMU factor across each GNSS outage); ESKF: "
            "multiplicative error-state Kalman filter with a standard ECEF strapdown")
    # RMSE: rows = quantity, columns = bias model x method; bold: the lowest
    # value for each bias model.
    rows = [(NAME[q] + (" (outages)" if ph == "outage" else ""), UNIT[q], FMT[q],
             {(x, b): r[(r.method == x) & (r.bias == b) & (r.phase == ph)][q].iloc[0]
              for x in methods for b in biases})
            for q, ph in SIM2_RMSE_ROWS]
    rows += [(f"Pos.\\ end O{k + 1} ({d:.0f}~s)", "m", "{:.1f}",
              {(x, b): ends[(x, b)][k] for x in methods for b in biases})
             for k, d in enumerate(durs)]
    body = []
    for name, unit, fmt, v in rows:
        cells = []
        for b in biases:
            cells += mark([[v[(x, b)]] for x in methods], [fmt], "min")
        cells = [c[0] for c in cells]
        body.append(" & ".join([f"{name} [{unit}]"] + cells) + r" \\")
    top, rule = group(1, nm)
    header = [top, rule, " & ".join(["RMSE"] + labels * len(biases)) + r" \\"]
    cap = (f"Sim~2, long-range ECEF flight with a FOG IMU: RMSE of the bias and "
           f"navigation states and the position error at the end of each outage "
           f"(RMS over $N = {R}$ runs), for each bias model. {what}. Bold: the lowest "
           f"value for each bias model.")
    write_tex(args.table_dir, "sim2_rmse.tex",
              table_env(cap, "tab:sim2_rmse", "l" + "c" * (nm * len(biases)), header,
                        body).replace("{table}", "{table*}"))
    # NEES: rows = state x method, columns = bias model x phase; bold: the
    # value closest to 3 for each state and column.
    phases = ["aided"] + [f"O{k + 1}" for k in range(len(spans))]
    ptex = ["Aided"] + [f"O{k + 1}" for k in range(len(spans))]
    body = []
    for bi, blk in enumerate(SIM2_NEES_BLOCKS):
        if bi:
            body.append(r"\cmidrule(lr){1-%d}" % (2 + len(phases) * len(biases)))
        vals = [[n[(n.method == x) & (n.bias == b) & (n.block == blk) &
                   (n.phase == ph)].NEES.iloc[0] for b in biases for ph in phases]
                for x in methods]
        cells = mark(vals, ["{:.2f}"] * len(vals[0]), "nees")
        for k, x in enumerate(methods):
            first = r"\multirow{%d}{*}{%s}" % (nm, NAME[blk]) if k == 0 else ""
            body.append(" & ".join([first, SIM2_METHODS[x]] + cells[k]) + r" \\")
    top, rule = group(2, len(phases))
    header = [top, rule, " & ".join(["State", "Filter"] + ptex * len(biases)) + r" \\"]
    outs = ", ".join(f"O{k + 1} {d:.0f}~s" for k, d in enumerate(durs))
    cap = (f"Sim~2: mean NEES (expected 3) in the aided flight and in each GNSS "
           f"outage ({outs}), for each bias model, $N = {R}$ runs; full "
           f"$3\\times3$ covariance for attitude, velocity and position, diagonal "
           f"for the biases. {what}. Bold: the value closest to 3.")
    write_tex(args.table_dir, "sim2_nees.tex",
              table_env(cap, "tab:sim2_nees", "ll" + "c" * (len(phases) * len(biases)),
                        header, body).replace("{table}", "{table*}"))


def write_common(args, rmse_rows, nees_rows, series):
    os.makedirs(args.out_dir, exist_ok=True)
    pd.DataFrame(rmse_rows).to_csv(os.path.join(args.out_dir, "rmse_summary.tsv"),
                                   sep="\t", index=False, float_format="%.6g")
    n = pd.DataFrame(nees_rows)
    n.to_csv(os.path.join(args.out_dir, "nees_summary.tsv"), sep="\t",
             index=False, float_format="%.6g")
    pd.concat(series).to_csv(os.path.join(args.out_dir, "nees_time.tsv"),
                             sep="\t", index=False, float_format="%.6g")
    with pd.option_context("display.width", 200, "display.max_rows", 500):
        print(pd.DataFrame(rmse_rows).round(4).to_string(index=False))
        print()
        keys = [c for c in n.columns if c not in ("NEES", "runs", "phase")]
        print(n.pivot_table(index=keys, columns="phase", values="NEES",
                            sort=False).round(2).to_string())


def write_tex(d, name, tex):
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, name), "w") as fh:
        fh.write(tex)
    print(f"wrote {os.path.join(d, name)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sim", choices=["sim1", "sim2"])
    ap.add_argument("manifest")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--table-dir", default=None)
    ap.add_argument("--exclude-runs", default=None,
                    help="sim1: comma-separated runs to leave out")
    args = ap.parse_args()
    {"sim1": sim1, "sim2": sim2}[args.sim](args)


if __name__ == "__main__":
    main()
