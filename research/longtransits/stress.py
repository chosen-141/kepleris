"""Matched-amplitude adversarial injection panel in real light curves."""

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

from acquire import ROOT
from conditional import loss
from contrast import contrast
from morphology import judge
from scan import DT, GRID, WIDTHS, compute, distance, lib, load, load_catalog, singles


def detect(X, m, l, k, y, t0):
    A = compute(X, m, l, inject=y)
    peaks = []
    for iw, width in enumerate(WIDTHS):
        a, b, w, s, q = A[iw]
        i = find_peaks(s, height=2.9, distance=max(width, 16))[0]
        for j in i:
            peaks.append(
                (k, 1, width, j, int(q[j]), GRID[j], s[j], a[j], b[j], 1 / w[j])
            )
    z = singles(
        pd.DataFrame(peaks, columns="kic sign width index q bk z loss sap se".split())
    )
    z = z[abs(z.bk - t0) < 0.85]
    if not len(z):
        return [0, 0, 0, 0, 0, 0]
    r = z.iloc[0]
    b = r.z >= 8 and judge(X, m, r, y)["box"]
    c = b and contrast(X, m, r, y)["clean"]
    return [r.bk - t0, r.width, r.z, int(r.z >= 8), int(b), int(c)]


def run():
    g, tt = load_catalog()
    l = lib()
    ids = pd.read_csv("cohort.csv").kepid
    h = DT * 30
    for k in ids:
        out = ROOT / f"{k}.stress"
        if out.exists():
            continue
        X = load(k)
        t = X[0]
        m = distance(t, g[k], tt) > 1
        A = compute(X, m, l)
        i = np.random.default_rng(k + 910110).choice(np.where(A[3, 2] > 0)[0])
        t0 = GRID[i]
        q = A[3, 4, i]
        scale = 10 / A[3, 2, i]
        x = (t - t0) / h
        dx = x + 0.45
        transit = loss(
            t, np.array([t0]), np.array([h]), np.array([0.018]), np.array([0.75])
        )[0]
        # Normalize geometric peak even when the central sample is missing.
        peak = 0.018**2 * 1e6 * (0.42 + 0.58 * np.sqrt(1 - 0.75**2)) / (1 - 0.58 / 3)
        rect = np.clip((0.45 - abs(x)) * 30 + 0.5, 0, 1)
        decay = (dx >= 0) * np.exp(-np.maximum(dx, 0))
        tri = np.maximum(0, 1 - abs(x) * 2)
        flare = -4.0 * (dx >= 0) * np.exp(-5 * np.maximum(dx, 0))
        rows = []
        for label, unit in [
            ("planet", transit / peak),
            ("rectangle", rect),
            ("spsd", decay),
            ("triangle", tri),
            ("flare", flare),
        ]:
            y = scale * unit * (X[3] == q)
            hit = detect(X, m, l, k, y, t0)
            rows.append([k, label, t0, scale, *hit])
        pd.DataFrame(
            rows, columns="kic kind bk scale offset width peak flag box clean".split()
        ).to_csv(out, index=False, float_format="%.9g")
        print(k, *(u[-1] for u in rows), flush=True)
    data = pd.concat([pd.read_csv(ROOT / f"{k}.stress") for k in ids])
    data.to_csv("stress.csv", index=False, float_format="%.9g")
    print(data.groupby("kind")[["flag", "box", "clean"]].sum())


if __name__ == "__main__":
    run()
