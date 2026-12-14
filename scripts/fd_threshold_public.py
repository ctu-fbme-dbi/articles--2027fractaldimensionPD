#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
===========================================================
D2 across a range of percentile thresholds (threshold sweep)
===========================================================
For every subject and hemisphere, fdt_paths is thresholded at
each percentile in PERCENTILES and the correlation dimension D2
is computed exactly as in compute_FD_sensitivity.py (same
normalisation, same box-counting, same cropping), so the 95th
percentile row reproduces the published values.

Output: results/FD_threshold_sweep.csv
  subject, group, hemisphere, percentile, D2, RMSE, R2,
  n_nonzero, threshold

Usage on MetaCentrum:  python3 fd_threshold_sweep.py
===========================================================
"""

import csv
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy.stats import linregress

# =========================================================
# SETTINGS
# =========================================================

BASE_DIR = Path("PATH")
RESULTS_DIR = BASE_DIR / "results"
OUT_CSV = RESULTS_DIR / "FD_threshold_sweep.csv"

PERCENTILES = list(range(50, 100))      # 50, 51, ..., 99
BOX_SIZES = [2, 4, 8, 16, 32]           # "std" set used in the paper
HEMISPHERES = ["LH", "RH"]

# =========================================================
# FUNCTIONS (identical to compute_FD_sensitivity.py)
# =========================================================


def get_group(subject_id):
    for g in ("CON", "RBD", "BIOPD"):
        if subject_id.startswith(g):
            return g
    return "UNKNOWN"


def compute_D2(volume, box_sizes):
    log_eps, log_S = [], []
    for eps in box_sizes:
        shape = np.array(volume.shape)
        new_shape = (shape // eps) * eps
        if np.any(new_shape == 0):
            continue
        cropped = volume[:new_shape[0], :new_shape[1], :new_shape[2]]
        reshaped = cropped.reshape(new_shape[0] // eps, eps,
                                   new_shape[1] // eps, eps,
                                   new_shape[2] // eps, eps)
        mu = reshaped.sum(axis=(1, 3, 5))
        mu = mu[mu > 0]
        if mu.size == 0:
            continue
        log_eps.append(np.log(eps))
        log_S.append(np.log(np.sum(mu ** 2)))
    if len(log_eps) < 3:
        return np.nan, np.nan, np.nan
    slope, intercept, r, _, _ = linregress(log_eps, log_S)
    res = np.array(log_S) - (slope * np.array(log_eps) + intercept)
    return slope, np.sqrt(np.mean(res ** 2)), r ** 2


# =========================================================
# MAIN
# =========================================================


def main():
    RESULTS_DIR.mkdir(exist_ok=True)
    fields = ["subject", "group", "hemisphere", "percentile", "D2",
              "RMSE", "R2", "n_nonzero", "threshold"]
    with open(OUT_CSV, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()

        for subj_dir in sorted(BASE_DIR.iterdir()):
            if not subj_dir.is_dir():
                continue
            subject = subj_dir.name
            group = get_group(subject)
            if group == "UNKNOWN":
                continue

            for hemi in HEMISPHERES:
                fdt = subj_dir / hemi / "fdt_paths.nii.gz"
                way = subj_dir / hemi / "waytotal"
                if not fdt.exists() or not way.exists():
                    continue

                data = nib.load(str(fdt)).get_fdata().astype(np.float64)
                waytotal = float(way.read_text().strip())
                if waytotal <= 0:
                    continue
                data /= waytotal
                nonzero = data[data > 0]
                if nonzero.size == 0:
                    continue

                for p in PERCENTILES:
                    thr = np.percentile(nonzero, p)
                    d = data.copy()
                    d[d < thr] = 0
                    total = d.sum()
                    if total <= 0:
                        continue
                    d /= total
                    D2, rmse, r2 = compute_D2(d, BOX_SIZES)
                    writer.writerow({
                        "subject": subject, "group": group,
                        "hemisphere": hemi, "percentile": p,
                        "D2": D2, "RMSE": rmse, "R2": r2,
                        "n_nonzero": int(np.sum(d > 0)),
                        "threshold": thr,
                    })
                f.flush()
                print(f"ok {subject} {hemi}")

    print(f"saved {OUT_CSV}")


if __name__ == "__main__":
    main()
