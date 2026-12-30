"""Centroid of missing photons across detector columns, to handle saturated rows."""

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

from profile_fit import D, K, a, b, exp, modes, outside, robust, trap


def neighbors():
    t = pd.read_csv(D / "gaiadr3", dtype={"source_id": str})
    t["east"] = (t.ra - t.ra.iloc[0]) * np.cos(np.deg2rad(t.dec.iloc[0])) * 3600
    t["north"] = (t.dec - t.dec.iloc[0]) * 3600
    t["sep"] = np.hypot(t.east, t.north)
    t["ratio_ppm"] = 1e6 * 10 ** (
        -0.4 * (t.phot_g_mean_mag - t.phot_g_mean_mag.iloc[0])
    )
    t = t.sort_values("sep").reset_index(drop=True)
    t.to_csv("neighbors.csv", index=False, float_format="%.12g")
    return t


def pixels(f, mode):
    with fits.open(f) as h:
        season = h[0].header["SEASON"]
        q = h[0].header["QUARTER"]
        v = h[1].data
        mask = h[2].data
        wcs = WCS(h[2].header)
        i = np.where((mask & (2 if mode == "core" else 1)) > 0)
        t = v.TIME.astype(float)
        X = v.FLUX[:, i[0], i[1]].astype(float)
        ok = (
            (v.QUALITY == 0)
            & np.isfinite(X).all(axis=1)
            & np.isfinite(t + v.POS_CORR1 + v.POS_CORR2)
        )
        t = t[ok]
        X = X[ok]
        A = np.column_stack([v.POS_CORR1[ok], v.POS_CORR2[ok]])
        delta = np.linalg.inv(wcs.pixel_scale_matrix)[0] / 3600
        floor = np.median(X.sum(axis=1))
        x0 = np.median(X @ i[1] / X.sum(axis=1))
        # Integrate in rows before estimating the horizontal moment.
        Y = np.column_stack([X.sum(axis=1), X @ (i[1] - x0)]) * 1e6 / floor
        keep = outside(t, K)
        # Slow roll and attitude terms are removed along with known stellar frequencies.
        for ix in np.array_split(np.arange(len(t)), max(1, round(np.ptp(t) / 22))):
            x = t[ix] - np.mean(t[ix])
            angle = 2 * np.pi * np.outer(x, modes[:14])
            B = np.column_stack(
                [
                    np.ones_like(x),
                    x,
                    x**2,
                    x**3,
                    A[ix],
                    np.sin(angle),
                    np.cos(angle),
                    np.sin(angle[:, :6]) * x[:, None],
                    np.cos(angle[:, :6]) * x[:, None],
                ]
            )
            k = keep[ix]
            if k.sum() < 2 * B.shape[1]:
                continue
            for _ in range(3):
                r = Y[ix] - B @ np.linalg.lstsq(B[k], Y[ix][k], rcond=1e-8)[0]
                k &= (abs(r[:, 0]) < 7 * robust(r[k, 0])) & (
                    abs(r[:, 1]) < 7 * robust(r[k, 1])
                )
            Y[ix] = r
    return t, Y, delta, season, q, len(v), len(t)


def extract():
    rows = []
    catalog = []
    for f in sorted(D.glob("*lpd-targ.fits.gz")):
        for mode in ["core", "all"]:
            t, Y, d, season, q, num, clean = pixels(f, mode)
            if mode == "core":
                catalog.append([f.name, q, season, num, clean, *d])
            for p, u in [(a, b), (b, a)]:
                for n in np.unique(np.rint((t - p.t0) / p.p).astype(int)):
                    x = t - p.t0 - n * p.p
                    ix = (abs(x) < 0.48) & (abs(u.off(t)) > 0.19)
                    if (
                        min(sum(x[ix] < -0.18), sum(x[ix] > 0.18)) < 5
                        or sum(abs(x[ix]) < p.h / 2) < 0.7 * p.h / exp["LC"]
                    ):
                        continue
                    z = -trap(x[ix], p, exp["LC"])
                    base = np.column_stack([np.ones_like(z), x[ix]])
                    z -= base @ np.linalg.lstsq(base, z, rcond=None)[0]
                    depth, moment = z @ Y[ix] / (z @ z)
                    rows.append([mode, p.code, q, season, n, *d, depth, moment])
    pd.DataFrame(
        catalog,
        columns=["file", "quarter", "season", "cadences", "retained", "col_e", "col_n"],
    ).to_csv("pixel_coverage.csv", index=False, float_format="%.8g")
    df = pd.DataFrame(
        rows,
        columns=[
            "mask",
            "koi",
            "q",
            "season",
            "n",
            "col_e",
            "col_n",
            "depth",
            "moment",
        ],
    )
    df.to_csv("column_events.csv", index=False, float_format="%.9g")
    return df


if __name__ == "__main__":
    neighbors()
    df = extract()
    print(
        df.groupby(["mask", "koi", "season"])[["depth", "moment"]].agg(
            ["mean", "sem", "median", "count"]
        )
    )
