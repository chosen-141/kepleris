"""Difference first moments against all catalogued Gaia sources in the prior field query."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.special import ndtr
from astropy.io import fits
from astropy.wcs import WCS
from columns import P, Q, R, files, read
from mixture import mean_contrasts

TARGET = "4910314961376339584"


def kernels(path, cells):
    g = (
        pd.read_csv(Q / "field.csv", dtype={"Source": str})
        .query("abs(DE_ICRS + 57.089) < 0.02")
        .reset_index(drop=True)
    )
    assert len(g) == 5
    with fits.open(path) as f:
        d = f[2].header
        W = WCS(d)
        origin = np.array([d["CRVAL1P"], d["CRVAL2P"]])
        delta = 2014.95 + float(f[1].header["TSTART"]) / 365.25 - 2016.0
    ra = g.RA_ICRS + g.pmRA * delta / (3600000 * np.cos(np.radians(g.DE_ICRS)))
    dec = g.DE_ICRS + g.pmDE * delta / 3600000
    xy = W.all_world2pix(np.column_stack([ra, dec]), 0) + origin
    offset = xy[:, None, :] - cells[None, :, :]
    widths = np.arange(0.5, 1.11, 0.15)
    kernel = []
    for s in widths:
        wt = (ndtr((offset + 0.5) / s) - ndtr((offset - 0.5) / s)).prod(axis=-1)
        kernel.append(wt @ cells / wt.sum(axis=1, keepdims=True))
    return g.Source.to_list(), np.array(kernel)


def locs(step, sec, path):
    t, F, xy, pos, cells = read(path, sec)
    ids, pred = kernels(path, cells)
    origin = cells.mean(0)
    Y = np.column_stack([F, F[:, None] * (xy - origin)])
    if sec == 104:
        G = pd.concat(
            [mean_contrasts(t, v, 60, 155, 185) for v in Y.T], axis=1
        ).dropna()
        control = G[(G.index < 0) | (G.index >= 8)].values
        jobs = [(w, G.loc[j].values) for j, w in enumerate("ABC")]
    else:
        delta = []
        for j in range(int(t.min() / P), int(t.max() / P) + 1):
            ref = (t >= j * P - 40) & (t < j * P - 4)
            index = np.argmin(abs(t - j * P))
            if abs(t[index] - j * P) > step / 100 or ref.sum() < 0.8 * 36 * 60 / step:
                continue
            d = Y[index] - Y[ref].mean(axis=0)
            if j == 0:
                jobs = [("peak", d)]
            else:
                delta.append(d)
        control = np.array(delta)
    out = []
    for w, v in jobs:
        # Subtract one real phase-matched control at a time, keeping moment covariances.
        Z = v[None, :] - np.vstack((np.median(control, axis=0), control))
        k = Z[:, 0] > 0
        X = Z[k, 1:] / Z[k, :1] + origin
        dist = np.linalg.norm(X[:, None, None, :] - pred, axis=3)
        a = ids.index(TARGET)
        for j, key in enumerate(ids):
            d = dist[:, :, j].min(1)
            margin = d - dist[:, :, a].max(1)
            out.append(
                [
                    sec,
                    step,
                    w,
                    key,
                    *X[0],
                    Z[0, 0],
                    len(control),
                    k[1:].sum(),
                    d[0],
                    dist[0, :, j].max(),
                    margin[0],
                    (margin[1:] <= 0).sum(),
                    *np.quantile(margin[1:], [0.05, 0.5, 0.95]),
                ]
            )
    return out


def run(base, fast):
    out = []
    for s, c, p in files(base, fast):
        out.extend(locs(c, s, p))
    V = pd.DataFrame(
        out,
        columns="sector cadence_s window Gaia x y flux controls positive nearest farthest margin ambiguous margin05 margin50 margin95".split(),
    )
    V.to_csv(R / "sources.csv", index=False, float_format="%.9g")
    print(
        V.query("cadence_s==20")[
            [
                "sector",
                "window",
                "Gaia",
                "controls",
                "positive",
                "nearest",
                "farthest",
                "margin",
                "ambiguous",
                "margin05",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
