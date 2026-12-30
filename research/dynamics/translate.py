"""Predict the catalog discrepancy at a supplied Holczer expected transit time.

Command line example from this folder: python translate.py 2.01 1450
The phase is defined only on the observed mission interval. Use an expected,
linear-ephemeris transit time, not the noisy measured transit center.
"""

import csv
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent


def discrepancy(koi, bkjd, root=ROOT):
    with (root / "models.csv").open() as f:
        r = next((q for q in csv.DictReader(f) if float(q["koi"]) == koi), None)
    if r is None:
        raise ValueError("No shared timing model")
    if not (float(r["first"]) <= bkjd <= float(r["last"])):
        raise ValueError("Outside the fitted mission baseline")
    a, b = map(math.radians, [float(r["ra"]), float(r["dec"])])
    unit = np.array([math.cos(a) * math.cos(b), math.sin(a) * math.cos(b), math.sin(b)])
    B = np.loadtxt(root / "sample_clock.csv", delimiter=",", skiprows=1)
    phase = np.interp(bkjd, B[:, 1] + B[:, 2:] @ unit, B[:, 0]) % 1
    return float(r["trained_sin_s"]) * math.sin(2 * math.pi * phase) + float(
        r["trained_cos_s"]
    ) * math.cos(2 * math.pi * phase)


if __name__ == "__main__":
    print(
        "Predicted phase-dependent Rowe minus Holczer term in seconds",
        discrepancy(*map(float, sys.argv[1:])),
    )
