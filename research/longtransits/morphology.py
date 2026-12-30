"""Descriptive morphology and centroid tests run on either sign."""

import numpy as np

from scan import CUT, DT


def trapezoid(x, k):
    def prim(v):
        a = np.minimum(abs(v), 0.5)
        return np.sign(v) * (a - 5 * np.maximum(a - 0.4, 0) ** 2)

    return k * (prim(x + 0.5 / k) - prim(x - 0.5 / k))


def judge(X, m, r, inject=None):
    i, j = np.searchsorted(X[0], r.bk + np.array([-2.25, 2.25]) * DT * r.width)
    mask = m[i:j] & (X[3, i:j] == r.q) & ((X[0, i:j] < CUT) == (r.bk < CUT))
    t, y, s = X[:3, i:j][:, mask]
    x = (t - r.bk) / (r.width * DT)
    w = trapezoid(x, r.width)
    o = abs(x) < 1.8
    h = abs(x) < 0.47
    mask0 = abs(x) > 0.58
    nc = h.sum()
    v = r.sign * (1 - y / np.median(y)) * 1e6
    b = r.sign * (1 - s / np.median(s)) * 1e6
    if inject is not None:
        v += r.sign * inject[i:j][mask]
        b += r.sign * inject[i:j][mask]
    depth = r.loss
    L = np.stack([x * 0 + 1, x, x * x], axis=1)

    def estimate(a, base, deg=3):
        if base.sum() <= deg:
            return a * 0 + np.nan
        c = np.linalg.lstsq(L[base, :deg], a[base], rcond=None)[0]
        return a - L[:, :deg] @ c

    u = estimate(v, mask0)
    raw = estimate(b, mask0)
    linear = estimate(v, mask0 & o, 2)

    def md(x):
        return np.median(x) if len(x) else np.nan

    def fit(Y):
        base = L[o]
        val = Y[o]
        if not np.isfinite(val).all():
            return np.nan
        mat = np.column_stack([base, w[o]])
        proj = np.linalg.pinv(mat)
        z = proj @ val
        return z[-1] / max(
            1e-12,
            np.sqrt(
                np.sum(proj[-1] ** 2) * np.sum((val - mat @ z) ** 2) / (len(val) - 4)
            ),
        )

    chi = fit(v)
    drop = md(u[h])
    rsap = md(raw[h])
    lin = md(linear[h])
    lo = md(u[(x < 0) & h])
    hi = md(u[(x >= 0) & h])
    h2 = np.sort(u[h])[:-2]
    mean2 = np.mean(h2) if len(h2) else np.nan
    edgeL = md(u[(x > -0.93) & (x < -0.54)])
    edgeR = md(u[(x > 0.54) & (x < 0.93)])
    q = dict(
        ncore=nc,
        red=chi,
        rawt=fit(b),
        left=lo,
        right=hi,
        outerL=edgeL,
        outerR=edgeR,
        med=drop,
        raw=rsap,
        trim=mean2,
        lin=lin,
    )
    # A reproducible heuristic, deliberately insensitive to sign.
    q["box"] = bool(
        nc >= 0.70 * r.width
        and chi >= 4.5
        and min(lo, hi, drop, rsap, mean2) > 0.43 * depth
        and max(lo, hi, drop, rsap) < 1.9 * depth
        and max(abs(edgeL), abs(edgeR)) < 0.60 * depth
        and abs(lin - depth) < 0.75 * depth
        and np.isfinite(edgeR)
    )
    if X.shape[0] > 5:
        for z, zname in zip(X[4:9, i:j][:, mask], ["cx", "cy", "bkg", "dx", "dy"]):
            q[zname] = fit(z)
    return q
