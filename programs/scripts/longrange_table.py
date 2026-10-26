#!/usr/bin/env python3
"""Build the RMSE tables for the long-range (GNSS outage) study.

Reads a TSV manifest (run, pose, bias, method, csv) written by
run_longrange_matrix.sh and prints three Excel-pasteable blocks:

  # All     : 5-state RMSE over the full run
  # Outage  : 5-state RMSE over the keyframes without GNSS (gnss == 0), and
              the horizontal (PosH) and vertical (PosV) position RMSE
  # PosEnd  : position error norm [m] at the end of each outage
  # PosEndH, PosEndV : horizontal and vertical position error [m] at the end
              of each outage

Each cell is the RMS over the Monte Carlo runs:
RMSE(state) = sqrt(mean_runs mean_t sum_axes err^2). Units: Att [rad],
Pos [m], Vel [m/s], AccBias [m/s^2], GyrBias [rad/s].

With --latex-dir DIR, it also writes LaTeX tables in the format of
plot_3sigma.py (RMSE + % improvement over SE(3)+CB, attitude in deg, gyro
bias in deg/s): longrange_<tag>_rmse_all.tex, longrange_<tag>_rmse_outage.tex
longrange_<tag>_pos_end.tex and longrange_<tag>_pos_hv.tex (horizontal and
vertical position error: RMSE over the outages and error at the end of each
outage). The tag (for example fog_obs) is also in the
table labels and captions, so tables of different cases can be in one
document.

Usage: longrange_table.py <manifest.tsv> [--latex-dir DIR] [--tag TAG]
"""
import argparse
import os
import sys
from collections import OrderedDict

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "..", "visualisations"))
import plot_3sigma as p3  # noqa: E402

# Manifest (pose, bias) -> plot_3sigma combo label
COMBO = {("SE3", "cb"): "SE3 + CB", ("SE3", "gm"): "SE3 + GM",
         ("SE23", "cb"): "SE23 + CB", ("SE23", "gm"): "SE23 + GM"}

STATES = OrderedDict([
    ("Att",  ["att_err_roll", "att_err_pitch", "att_err_yaw"]),
    ("Pos",  ["pos_err_n", "pos_err_e", "pos_err_d"]),
    ("Vel",  ["vel_err_n", "vel_err_e", "vel_err_d"]),
    ("AccB", ["acc_bias_err_x", "acc_bias_err_y", "acc_bias_err_z"]),
    ("GyrB", ["gyro_bias_err_x", "gyro_bias_err_y", "gyro_bias_err_z"]),
])


def stats(csv):
    """Mean squared error per state (all / outage, with the horizontal PosH
    and vertical PosV position in the outage) and the outage-end position
    errors (norm, horizontal, vertical)."""
    df = pd.read_csv(csv)
    out = df["gnss"].to_numpy() == 0
    mse_all = {k: (df[c].to_numpy() ** 2).sum(1).mean() for k, c in STATES.items()}
    mse_out = {k: (df[c].to_numpy()[out] ** 2).sum(1).mean()
               for k, c in STATES.items()}
    pos = df[STATES["Pos"]].to_numpy()
    mse_out["PosH"] = (pos[out, :2] ** 2).sum(1).mean()
    mse_out["PosV"] = (pos[out, 2] ** 2).mean()
    # Last keyframe of each outage: gnss goes 0 -> 1 at the next keyframe.
    ends = np.flatnonzero(out[:-1] & ~out[1:])
    end = pos[ends]
    return (mse_all, mse_out, np.linalg.norm(end, axis=1),
            np.hypot(end[:, 0], end[:, 1]), np.abs(end[:, 2]))


def latex_num(x):
    """3 significant figures; x 10^n form for small values (FOG biases are
    ~1e-3 m/s^2 and ~1e-5 deg/s, which %.2f shows as 0.00)."""
    if x is None or not np.isfinite(x):
        return "--"
    if x == 0 or abs(x) >= 0.1:
        return f"{x:.2f}" if abs(x) < 1000 else f"{x:.0f}"
    m, e = f"{x:.2e}".split("e")
    return rf"${m}\times10^{{{int(e)}}}$"


# Caption text for each case-tag part
CASE_TEXT = {"fog": "FOG IMU", "rlg": "RLG IMU",
             "nom": "nominal profile", "obs": "observable profile",
             "single": "one IMU factor in each outage",
             "ecef": "ECEF frame"}


def write_latex(rows, out_dir, tag):
    """Write the LaTeX tables (all / outage / outage-end position error)."""
    p3._latex_num = latex_num  # this table only; plot_3sigma is not changed
    runs = OrderedDict()       # combo label -> [dataframe per run]
    for _run, pose, bias, _method, csv in rows:
        if (pose, bias) in COMBO and os.path.exists(csv):
            runs.setdefault(COMBO[(pose, bias)], []).append(pd.read_csv(csv))
    if not runs:
        return
    n_runs = max(len(v) for v in runs.values())

    def datasets(select):
        out = []
        for lbl, dfs in runs.items():
            dfs = [select(d).reset_index(drop=True) for d in dfs]
            out.append((lbl, p3._mc_average(dfs) if len(dfs) > 1 else dfs[0]))
        return out

    os.makedirs(out_dir, exist_ok=True)
    note = "% Requires \\usepackage{booktabs} and \\usepackage{xcolor}.\n"
    parts = tag.split("_")
    aid = "GNSS" if "gnss" in parts else "RTK"  # aiding source of the case
    case = ", ".join(CASE_TEXT.get(p, p) for p in parts if p != "gnss")
    pre = f"longrange_{tag}"
    for name, sel, what in (
            ("all", lambda d: d, "full flight"),
            ("outage", lambda d: d[d["gnss"] == 0], "GNSS outages only")):
        tex = p3.latex_full_table(datasets(sel), "group", n_runs)
        tex = tex.replace("Estimation RMSE and relative improvement (group).",
                          f"Long-range {aid} flight ({case}), {what}: "
                          "estimation RMSE and relative improvement.")
        tex = tex.replace("tab:rmse_group", f"tab:{pre}_rmse_{name}")
        with open(os.path.join(out_dir, f"{pre}_rmse_{name}.tex"), "w") as fh:
            fh.write(note + tex + "\n")

    # Position error norm at the end of each outage (RMS over the runs)
    ends = {}
    for lbl, dfs in runs.items():
        e = np.array([stats_end(d) for d in dfs])
        ends[lbl] = np.sqrt((e ** 2).mean(0))
    n_out = min(len(v) for v in ends.values())
    durs = outage_durations(next(iter(runs.values()))[0])[:n_out]
    header = ["Method"] + [f"{d:.0f} s" for d in durs]
    body = [" & ".join([p3.LATEX_COMBO[lbl]] +
                       [f"{v:.2f}" for v in ends[lbl][:n_out]]) + r" \\"
            for lbl in p3.RMSE_COLS if lbl in ends]
    banner = [rf" & \multicolumn{{{n_out}}}{{c}}{{Outage length}} \\",
              rf"\cmidrule(lr){{2-{1 + n_out}}}"]
    tex = p3._latex_table(
        f"Long-range {aid} flight ({case}): position error [m] at the end of "
        "each GNSS outage." + p3._mc_note(n_runs),
        f"tab:{pre}_pos_end", "l" + "c" * n_out, header, body,
        banner=banner)
    with open(os.path.join(out_dir, f"{pre}_pos_end.tex"), "w") as fh:
        fh.write(note + tex + "\n")

    # Horizontal and vertical position error: RMSE over the outages and the
    # error at the end of each outage (RMS over the runs).
    hv = {}
    for lbl, dfs in runs.items():
        st = [stats_hv(d) for d in dfs]
        rms_h = np.sqrt(np.mean([x[0] for x in st]))
        rms_v = np.sqrt(np.mean([x[1] for x in st]))
        end_h = np.sqrt((np.array([x[2][:n_out] for x in st]) ** 2).mean(0))
        end_v = np.sqrt((np.array([x[3][:n_out] for x in st]) ** 2).mean(0))
        hv[lbl] = [rms_h, rms_v] + [v for hv_pair in zip(end_h, end_v)
                                    for v in hv_pair]
    n_col = 2 + 2 * n_out
    header = ["Method"] + ["Hor.", "Vert."] * (1 + n_out)
    body = [" & ".join([p3.LATEX_COMBO[lbl]] + [f"{v:.2f}" for v in hv[lbl]])
            + r" \\" for lbl in p3.RMSE_COLS if lbl in hv]
    groups = ["RMSE in outages"] + [f"End of {d:.0f} s outage" for d in durs]
    banner = [" & " + " & ".join(rf"\multicolumn{{2}}{{c}}{{{g}}}"
                                 for g in groups) + r" \\",
              " ".join(rf"\cmidrule(lr){{{2 + 2 * i}-{3 + 2 * i}}}"
                       for i in range(len(groups)))]
    tex = p3._latex_table(
        f"Long-range {aid} flight ({case}): horizontal and vertical position "
        "error [m], RMSE over the GNSS outages and error at the end of each "
        "outage." + p3._mc_note(n_runs),
        f"tab:{pre}_pos_hv", "l" + "c" * n_col, header, body, wide=True,
        banner=banner)
    with open(os.path.join(out_dir, f"{pre}_pos_hv.tex"), "w") as fh:
        fh.write(note + tex + "\n")
    print(f"wrote LaTeX tables to {out_dir}", file=sys.stderr)


def stats_hv(df):
    """Horizontal and vertical position MSE over the outages, and the
    horizontal and vertical error at the end of each outage."""
    out = df["gnss"].to_numpy() == 0
    pos = df[STATES["Pos"]].to_numpy()
    ends = np.flatnonzero(out[:-1] & ~out[1:])
    return ((pos[out, :2] ** 2).sum(1).mean(), (pos[out, 2] ** 2).mean(),
            np.hypot(pos[ends, 0], pos[ends, 1]), np.abs(pos[ends, 2]))


def stats_end(df):
    """Position error norm at the last keyframe of each outage."""
    out = df["gnss"].to_numpy() == 0
    ends = np.flatnonzero(out[:-1] & ~out[1:])
    return np.linalg.norm(df[STATES["Pos"]].to_numpy()[ends], axis=1)


def outage_durations(df):
    """Outage lengths [s] from the gnss column."""
    t = df["t"].to_numpy()
    out = np.r_[0, (df["gnss"].to_numpy() == 0).astype(int), 0]
    edges = np.flatnonzero(np.diff(out))
    return [t[min(i1, len(t) - 1)] - t[max(i0 - 1, 0)]
            for i0, i1 in zip(edges[::2], edges[1::2])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("--latex-dir", default=None)
    ap.add_argument("--tag", default="fog_nom",
                    help="case tag <imu>_<nom|obs> for the LaTeX names")
    args = ap.parse_args()
    prec = int(os.environ.get("PREC", "3"))
    rows = [l.rstrip("\n").split("\t") for l in open(args.manifest) if l.strip()]
    if args.latex_dir:
        write_latex(rows, os.path.expanduser(args.latex_dir), args.tag)
    combos = OrderedDict()   # (pose, bias, method) -> list of stats per run
    for _run, pose, bias, method, csv in rows:
        try:
            s = stats(csv)
        except Exception as e:  # missing / failed run
            print(f"skip {csv}: {e}", file=sys.stderr)
            continue
        combos.setdefault((pose, bias, method), []).append(s)

    blocks = OrderedDict([("All", []), ("Outage", []), ("PosEnd", []),
                          ("PosEndH", []), ("PosEndV", [])])
    keys = {"All": list(STATES), "Outage": list(STATES) + ["PosH", "PosV"]}
    n_end = 0
    for (pose, bias, method), runs in combos.items():
        label = [pose, bias.upper(), method, str(len(runs))]
        for name, i in (("All", 0), ("Outage", 1)):
            blocks[name].append(label + [
                f"{np.sqrt(np.mean([r[i][k] for r in runs])):.{prec}e}"
                for k in keys[name]])
        for name, i in (("PosEnd", 2), ("PosEndH", 3), ("PosEndV", 4)):
            ends = np.array([r[i] for r in runs])
            n_end = max(n_end, ends.shape[1])
            blocks[name].append(label + [
                f"{v:.{prec}f}" for v in np.sqrt((ends ** 2).mean(0))])

    outs = [f"Out{i + 1}" for i in range(n_end)]
    headers = {"All": keys["All"], "Outage": keys["Outage"],
               "PosEnd": outs, "PosEndH": outs, "PosEndV": outs}
    for name, body in blocks.items():
        header = ["Pose", "Bias", "Method", "Runs"] + headers[name]
        w = [max(len(r[i]) for r in [header] + body) for i in range(len(header))]
        print(f"\n# {name}")
        for r in [header] + body:
            print("  ".join(s.ljust(w[i]) if i < 3 else s.rjust(w[i])
                            for i, s in enumerate(r)))


if __name__ == "__main__":
    main()
