"""Explore rotation-spaced transient trains using the existing 278-star cohort."""

from pathlib import Path
from series import C, ROOT, E
import numpy as np
import pandas as pd
from astropy.io import fits
import bottleneck as bn
import argparse


def one(base, file, P):
    H = fits.getdata(base / file)
    m = (H["QUALITY"] == 0) & np.isfinite(H["TIME"] + H["PDCSAP_FLUX"] + H["SAP_FLUX"])
    t = H["TIME"][m]
    a = H["PDCSAP_FLUX"][m].astype(float)
    y = a / np.median(a)
    s = H["SAP_FLUX"][m].astype(float)
    s = s / np.median(s)
    # Sample every ~10 min, require 20 samples inside a nominal 60 min box.
    u = t[::5]

    def average(v, centres, w):
        i, j = t.searchsorted(centres - w / 2), t.searchsorted(centres + w / 2)
        total = np.r_[0, np.cumsum(v)]
        return np.where(
            j - i >= w * 720 * 0.65,
            (total[j] - total[i]) / np.maximum(1, j - i),
            np.nan,
        )

    hr = average(y, u, 1 / 24)
    k = np.nanargmax(hr)
    peak = (u[k], hr[k] - 1, average(s, u[k], 1 / 24) - 1)
    if not 0.12 <= P <= 1.0:
        return peak, [], 0
    # The median of five surrounding rotations on each side predicts a recurring waveform.
    # Exclude the central three rotations from the comparison set.
    w = min(0.18 * P, 1 / 24)
    z = u[:, None] + P * np.array([-5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7])
    data = []
    for v in (y, s):
        x = average(v, z, w)
        ref = x[:, [0, 1, 2, 3, 4, 8, 9, 10, 11, 12]]
        ok = (np.isfinite(ref[:, :5]).sum(1) >= 2) & (
            np.isfinite(ref[:, 5:]).sum(1) >= 2
        )
        r = bn.nanmedian(ref, axis=1)
        d = x[:, 5:8] / r[:, None] - 1
        d[~ok] = np.nan
        data.append(d)
    # Score by the weakest amplitude against the exploratory ratios 1, 1/5, 1/15.
    A = np.minimum(*data)
    contrast = np.minimum.reduce([A[:, 0], 5 * A[:, 1], 15 * A[:, 2]])
    valid = np.isfinite(A).all(axis=1) & (A[:, 0] > A[:, 1]) & (A[:, 1] > A[:, 2])
    if not valid.any():
        return peak, [], 0
    top = np.argmax(np.where(valid, contrast, -np.inf))
    return peak, [u[top], contrast[top], *data[0][top], *data[1][top]], int(valid.sum())


def run(base):
    P = pd.read_csv(E / "search.csv").set_index("tic").rotation
    maxima = []
    triples = []
    for r in pd.read_csv(C / "cohort.csv").itertuples():
        for file in (r.search, r.check):
            sector = int(file.split("-")[1][1:])
            p, z, n = one(base, file, P[r.tic])
            maxima.append([r.tic, sector, *p])
            if z:
                triples.append([r.tic, sector, P[r.tic], n, *z])
    m = pd.DataFrame(maxima, columns="tic sector btjd pdc sap".split())
    z = pd.DataFrame(
        triples,
        columns="tic sector period valid btjd score pdc1 pdc2 pdc3 sap1 sap2 sap3".split(),
    )
    for a, col, name in [(m, "pdc", "hour"), (z, "score", "trains")]:
        a.sort_values(col, ascending=False, inplace=True)
        print(name, len(a), a.tic.nunique(), a.head(10).round(6).to_string(index=False))
        a.to_csv(ROOT / (name + ".csv"), index=False, float_format="%.10g")
    print("valid triplet locations", z.valid.sum())


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("base", type=Path)
    run(p.parse_args().base)
