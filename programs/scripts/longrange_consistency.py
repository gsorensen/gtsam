#!/usr/bin/env python3
"""Consistency of the long-range results in the GNSS outages.

For each manifest (run, pose, bias, method, csv) written by
run_longrange_matrix.sh, and for each filter (SE3/SE23 x CB/GM), print over
all Monte Carlo runs and all outage keyframes (gnss == 0):

  in3s : percentage of error components inside +/-3 sigma (expected 99.7)
  NEES : mean diagonal NEES sum_i (e_i / sigma_i)^2 of the 3-d block. Its
         expected value is exactly 3 for a consistent filter, also when the
         block has correlations (E[e_i^2] = P_ii). > 3: overconfident,
         < 3: conservative.
  s3   : mean norm of the 3-sigma vector [m, m/s or rad]

Frames: the smoothers write the 3-sigma columns in the frames of the errors
(NED position/velocity, Euler angles; CovarianceFrames.hpp). Result CSVs from
before that fix have the raw marginals, which are in the body frame
(attitude, SE23 velocity and position, Pose3 position; the SE3 velocity is
NED). For those, use --old-frames: the errors are then rotated into the body
frame with the estimated attitude before the test.

Usage: longrange_consistency.py [--old-frames] <manifest.tsv> [...]
"""
import sys

import numpy as np
import pandas as pd

POS = ["pos_err_n", "pos_err_e", "pos_err_d"]
VEL = ["vel_err_n", "vel_err_e", "vel_err_d"]
ATT = ["att_err_roll", "att_err_pitch", "att_err_yaw"]
S_POS = ["sig3_pos_n", "sig3_pos_e", "sig3_pos_d"]
S_VEL = ["sig3_vel_n", "sig3_vel_e", "sig3_vel_d"]
S_ATT = ["sig3_roll", "sig3_pitch", "sig3_yaw"]


def rot_zyx(roll, pitch, yaw):
    """Body-to-NED rotations (n x 3 x 3), R = Rz(yaw) Ry(pitch) Rx(roll)."""
    cr, sr = np.cos(roll), np.sin(roll)
    cp, sp = np.cos(pitch), np.sin(pitch)
    cy, sy = np.cos(yaw), np.sin(yaw)
    R = np.empty((len(roll), 3, 3))
    R[:, 0, 0] = cy * cp
    R[:, 0, 1] = cy * sp * sr - sy * cr
    R[:, 0, 2] = cy * sp * cr + sy * sr
    R[:, 1, 0] = sy * cp
    R[:, 1, 1] = sy * sp * sr + cy * cr
    R[:, 1, 2] = sy * sp * cr - cy * sr
    R[:, 2, 0] = -sp
    R[:, 2, 1] = cp * sr
    R[:, 2, 2] = cp * cr
    return R


def errors_ned(df):
    """Outage errors (pos, vel, att) and sigmas, both in NED / Euler angles."""
    d = df[df["gnss"] == 0]
    return {"Pos": (d[POS].to_numpy(), d[S_POS].to_numpy() / 3.0),
            "Vel": (d[VEL].to_numpy(), d[S_VEL].to_numpy() / 3.0),
            "Att": (d[ATT].to_numpy(), d[S_ATT].to_numpy() / 3.0)}


def errors_in_cov_frame(df, pose):
    """Outage errors (pos, vel, att) in the frames of their covariances."""
    d = df[df["gnss"] == 0]
    R_est = rot_zyx(d["roll"].to_numpy(), d["pitch"].to_numpy(),
                    d["yaw"].to_numpy())
    Rt = np.transpose(R_est, (0, 2, 1))
    e_pos = np.einsum("nij,nj->ni", Rt, d[POS].to_numpy())  # body
    e_vel = d[VEL].to_numpy()                               # NED
    if pose == "SE23":
        e_vel = np.einsum("nij,nj->ni", Rt, e_vel)          # body
    # Attitude: rotation vector of R_est^T R_true (small angles).
    true = d[["roll", "pitch", "yaw"]].to_numpy() - d[ATT].to_numpy()
    R_true = rot_zyx(true[:, 0], true[:, 1], true[:, 2])
    M = np.einsum("nji,njk->nik", R_est, R_true)
    e_att = 0.5 * np.stack([M[:, 2, 1] - M[:, 1, 2], M[:, 0, 2] - M[:, 2, 0],
                            M[:, 1, 0] - M[:, 0, 1]], axis=1)
    return {"Pos": (e_pos, d[S_POS].to_numpy() / 3.0),
            "Vel": (e_vel, d[S_VEL].to_numpy() / 3.0),
            "Att": (e_att, d[S_ATT].to_numpy() / 3.0)}


def main():
    args = sys.argv[1:]
    old_frames = "--old-frames" in args
    for manifest in [a for a in args if a != "--old-frames"]:
        rows = [l.rstrip("\n").split("\t") for l in open(manifest) if l.strip()]
        acc = {}  # (pose, bias, method) -> state -> list of (e, sigma)
        for _run, pose, bias, method, csv in rows:
            try:
                df = pd.read_csv(csv)
            except Exception as ex:
                print(f"skip {csv}: {ex}", file=sys.stderr)
                continue
            blocks = (errors_in_cov_frame(df, pose) if old_frames
                      else errors_ned(df))
            for st, es in blocks.items():
                acc.setdefault((pose, bias, method), {}).setdefault(st, []).append(es)

        print(f"\n# {manifest}  (outages; expected in3s 99.7 %, NEES 3)")
        print(f"{'Pose':5s} {'Bias':4s} {'Method':11s} {'Runs':>4s}" +
              "".join(f"  {s:>6s} in3s   NEES      s3" for s in ("Pos", "Vel", "Att")))
        for (pose, bias, method), blocks in acc.items():
            line = f"{pose:5s} {bias.upper():4s} {method:11s} {len(blocks['Pos']):4d}"
            for st in ("Pos", "Vel", "Att"):
                e = np.concatenate([x[0] for x in blocks[st]])
                s = np.concatenate([x[1] for x in blocks[st]])
                ok = s > 0
                in3 = 100.0 * np.mean(np.abs(e[ok]) <= 3.0 * s[ok])
                nees = np.mean(np.sum(np.where(ok, (e / np.where(ok, s, 1)) ** 2, 0), axis=1))
                s3 = np.mean(np.linalg.norm(3.0 * s, axis=1))
                fmt = ".3g" if st != "Att" else ".2e"
                line += f"  {in3:11.1f} {nees:6.2f} {s3:7{fmt}}"
            print(line)


if __name__ == "__main__":
    main()
