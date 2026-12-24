"""Difference local Kepler pixels for KIC 2437884. Run from research/stamps."""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent))
from astrometry import Mosaic, central, fit, gaia, plate, psf, root, sky_to_xy
from direct import Direct

TARGET = "2051293427302195584"
QUARTERS = [1, 2, 3, 4, 13]
P, T0 = 3.306417, 132.405
PHASES = [0.0, 0.5, 0.25, 0.75, 0.50625]


def neighbors():
    g = gaia("6791")
    a = g[g.source_id == TARGET].iloc[0]
    z = sky_to_xy(a.ra, a.dec)[0]
    g[["east", "north"]] = sky_to_xy(g.ra, g.dec) - z
    g["sep"] = np.hypot(g.east, g.north)
    return a, z, g[g.sep <= 12].sort_values("sep").reset_index(drop=True)


def cut(q, method, target):
    # Reuse exactly the parent calibration sample without modifying its files.
    c = pd.read_csv(root / f"calcheck{q}.csv")
    beta = fit(c.x.values, c.y.values, sky_to_xy(c.g_ra, c.g_dec))
    M = (Direct if method == "raw" else Mosaic)("6791", q)
    x, y = central(M, beta, target.ra, target.dec)
    t, A, X, Y, g = M.cut(x, y, r=3)
    tiles = np.unique(M.idx[Y, X])
    M.data.cache_clear()
    assert g.all() and np.isfinite(t).all()
    return dict(
        t=t,
        A=A,
        X=X,
        Y=Y,
        x=x,
        y=y,
        beta=beta,
        width=c.width.median(),
        cal=c[["cv_e", "cv_n"]].to_numpy(),
        tiles=tiles,
    )


def stacks(d, phase, epoch=T0, period=P, half=0.025, inner=0.08, outer=0.16):
    t, A = d["t"], d["A"]
    cycles, images = [], []
    for k in range(
        int(np.floor((t[0] - epoch) / period)) - 1,
        int(np.ceil((t[-1] - epoch) / period)) + 1,
    ):
        u = t - (epoch + (k + phase) * period)
        l, r = (u > -outer) & (u < -inner), (u > inner) & (u < outer)
        core = abs(u) < half
        if min(l.sum(), r.sum(), core.sum()) < 2:
            continue
        a = (u[core].mean() - u[l].mean()) / (u[r].mean() - u[l].mean())
        diff = (
            (1 - a) * A[l].mean(0, dtype=float)
            + a * A[r].mean(0, dtype=float)
            - A[core].mean(0, dtype=float)
        )
        if np.isfinite(diff).all():
            cycles.append(k)
            images.append(diff)
    return np.array(cycles), np.array(images)


def robust(V):
    med = np.median(V, axis=0)
    mad = 1.4826 * np.median(abs(V - med), axis=0)
    return np.clip(V, med - 4 * mad, med + 4 * mad)


def grid(d, offsets, z):
    # Invert the local plate on each season. Start with the linear WCS approximation.
    beta = d["beta"]
    inv = np.linalg.inv(beta[1:3] / 100.0)
    xy = offsets @ inv + [d["x"], d["y"]]
    for _ in range(5):
        xy -= (plate(*xy.T) @ beta - z - offsets) @ inv
    r2 = (d["X"].ravel()[None, :] - xy[:, 0, None]) ** 2 + (
        d["Y"].ravel()[None, :] - xy[:, 1, None]
    ) ** 2
    return np.exp(-0.5 * r2 / d["width"] ** 2)


def project(d, offsets, z):
    kernels = grid(d, offsets, z)
    kernels -= kernels.mean(axis=1, keepdims=True)
    return kernels / np.linalg.norm(kernels, axis=1, keepdims=True)


def process(method, save=None):
    target, z, g = neighbors()
    rows, evs, pixels = [], [], []
    frames = {}
    for q in QUARTERS:
        print(method, q, flush=True)
        d = cut(q, method, target)
        if save:
            np.savez(save / f"{method}{q}.npz", **d)
        core = (d["X"] - d["x"]) ** 2 + (d["Y"] - d["y"]) ** 2 < 1.5**2
        for phase in PHASES:
            k, V = stacks(d, phase)
            W = robust(V)
            image = W.mean(axis=0)
            u, v, w, e = psf(d["X"], d["Y"], image, np.ones_like(core))
            E, N = (plate(u, v) @ d["beta"])[0] - z
            val = V[:, core].sum(axis=1)
            frames[q, phase] = (d, k, W.reshape(len(W), -1))
            rows.append(
                dict(
                    method=method,
                    q=q,
                    phase=phase,
                    n=len(V),
                    positive=(val > 0).sum(),
                    loss=val.mean(),
                    sem=val.std(ddof=1) / np.sqrt(len(val)),
                    med=np.median(val),
                    east=E,
                    north=N,
                    offset=np.hypot(E, N),
                    width=w,
                    shape_error=e,
                    cal_width=d["width"],
                    tiles=" ".join(map(str, d["tiles"])),
                )
            )
            for n, loss in zip(k, val):
                evs.append(dict(method=method, q=q, phase=phase, cycle=n, loss=loss))
            for x, y, v in zip(d["X"].ravel(), d["Y"].ravel(), image.ravel()):
                pixels.append(
                    dict(method=method, q=q, phase=phase, col=x, row=y, loss=v)
                )
    for arr, name in [(rows, "quarters"), (evs, "events"), (pixels, "images")]:
        pd.DataFrame(arr).to_csv(
            OUT / f"{method}_{name}.csv", index=False, float_format="%.9g"
        )
    return frames


if __name__ == "__main__":
    cache = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    if cache is not None:
        cache.mkdir(parents=True, exist_ok=True)
    for method in ["raw", "residual"]:
        process(method, cache)
