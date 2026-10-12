#!/usr/bin/env python3
"""Build the RMSE tables for the long-range (GNSS outage) study.

Reads a TSV manifest (run, pose, bias, method, csv) written by
run_longrange_matrix.sh and prints three Excel-pasteable blocks:

  # All     : 5-state RMSE over the full run
  # Outage  : 5-state RMSE over the keyframes without GNSS (gnss == 0)
  # PosEnd  : position error norm [m] at the end of each outage

Each cell is the RMS over the Monte Carlo runs:
RMSE(state) = sqrt(mean_runs mean_t sum_axes err^2). Units: Att [rad],
Pos [m], Vel [m/s], AccBias [m/s^2], GyrBias [rad/s].
"""
import os
import sys
from collections import OrderedDict

import numpy as np
import pandas as pd

STATES = OrderedDict([
    ("Att",  ["att_err_roll", "att_err_pitch", "att_err_yaw"]),
    ("Pos",  ["pos_err_n", "pos_err_e", "pos_err_d"]),
    ("Vel",  ["vel_err_n", "vel_err_e", "vel_err_d"]),
    ("AccB", ["acc_bias_err_x", "acc_bias_err_y", "acc_bias_err_z"]),
    ("GyrB", ["gyro_bias_err_x", "gyro_bias_err_y", "gyro_bias_err_z"]),
])


def stats(csv):
    """Mean squared error per state (all / outage) and outage-end errors."""
    df = pd.read_csv(csv)
    out = df["gnss"].to_numpy() == 0
    mse_all = {k: (df[c].to_numpy() ** 2).sum(1).mean() for k, c in STATES.items()}
    mse_out = {k: (df[c].to_numpy()[out] ** 2).sum(1).mean()
               for k, c in STATES.items()}
    # Last keyframe of each outage: gnss goes 0 -> 1 at the next keyframe.
    ends = np.flatnonzero(out[:-1] & ~out[1:])
    pos = df[STATES["Pos"]].to_numpy()
    return mse_all, mse_out, np.linalg.norm(pos[ends], axis=1)


def main():
    prec = int(os.environ.get("PREC", "3"))
    rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if l.strip()]
    combos = OrderedDict()   # (pose, bias, method) -> list of stats per run
    for _run, pose, bias, method, csv in rows:
        try:
            s = stats(csv)
        except Exception as e:  # missing / failed run
            print(f"skip {csv}: {e}", file=sys.stderr)
            continue
        combos.setdefault((pose, bias, method), []).append(s)

    blocks = OrderedDict([("All", []), ("Outage", []), ("PosEnd", [])])
    n_end = 0
    for (pose, bias, method), runs in combos.items():
        label = [pose, bias.upper(), method, str(len(runs))]
        for name, i in (("All", 0), ("Outage", 1)):
            blocks[name].append(label + [
                f"{np.sqrt(np.mean([r[i][k] for r in runs])):.{prec}e}"
                for k in STATES])
        ends = np.array([r[2] for r in runs])
        n_end = max(n_end, ends.shape[1])
        blocks["PosEnd"].append(label + [
            f"{v:.{prec}f}" for v in np.sqrt((ends ** 2).mean(0))])

    headers = {"All": list(STATES), "Outage": list(STATES),
               "PosEnd": [f"Out{i + 1}" for i in range(n_end)]}
    for name, body in blocks.items():
        header = ["Pose", "Bias", "Method", "Runs"] + headers[name]
        w = [max(len(r[i]) for r in [header] + body) for i in range(len(header))]
        print(f"\n# {name}")
        for r in [header] + body:
            print("  ".join(s.ljust(w[i]) if i < 3 else s.rjust(w[i])
                            for i, s in enumerate(r)))


if __name__ == "__main__":
    main()
