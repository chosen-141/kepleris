"""Conditional local box and chord fits including incompletely covered events."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from acquire import HERE
from all192 import E2, R
from analyze import step
from audit192 import E, H, P, fit_events

TRIALS = [
    ("A", P, E, H),
    ("B", R, E2, H),
    ("C", 37.768590168, 162.68978775, 0.10216825),
]


def kernels(t, n, duration, slope, dt, dp, model):
    # Integrate a trapezoid exactly across a long cadence. Optional intensity is evaluated at mid-exposure.
    x = t - dt - dp * n
    r = duration * 0.5
    a = duration * slope

    def primitive(s):
        u = np.minimum(abs(s), r)
        return np.sign(s) * (u - np.maximum(u - (r - a), 0) ** 2 / (2 * a))

    v = (primitive(x + step / 2) - primitive(x - step / 2)) / step
    if model == "chord":
        # Linear limb darkening on a uniformly traversed central chord.
        mu = np.sqrt(np.maximum(1 - (x / r) ** 2, 0))
        v *= 0.5 + 0.5 * mu
    return v


def project(t, y, n):
    # Residual orthogonal to an intercept and local slope per covered window.
    k = n - n.min()

    def avg(v):
        return np.bincount(k, weights=v)[k] / np.bincount(k)[k]

    u = t - avg(t)
    z = y - avg(y)
    return z - u * avg(z * u) / np.maximum(avg(u * u), 1e-12)


def covered(X, p, e, h, width=0.60):
    t = X.TIME.to_numpy()
    sigma = np.empty(len(t))
    for q in X.quarter.unique():
        m = X.quarter.values == q
        yy = X.PDCSAP_FLUX.values[m]
        sigma[m] = 1.4826 * np.median(abs(np.diff(yy))) / np.sqrt(2.0)
    n = np.rint((t - e) / p).astype(int)
    x = t - (e + n * p)
    ok = abs(x) < width
    use = np.zeros_like(t, dtype=bool)
    for cycle in np.unique(n[ok]):
        m = ok & (n == cycle)
        a = x[m]
        # A usable local trend can be fitted on both sides even if the core was incomplete.
        if (
            (abs(a) < h / 2).sum() >= 1
            and (a < -0.16).sum() >= 2
            and (a > 0.16).sum() >= 2
        ):
            use |= m
    return pd.DataFrame(
        {
            "cycle": n[use],
            "dt": x[use],
            "y": X.PDCSAP_FLUX.values[use],
            "a": X.SAP_FLUX.values[use],
            "s": sigma[use],
            "check": X.check.values[use],
            "q": X.quarter.values[use],
        }
    )


def solve(Y, h, model="trap", opt=True):
    t, n, y, s = Y.dt.values, Y.cycle.values, Y.y.values, Y.s.values
    y = -project(t, y, n)
    # Fit a signed depth with a separate exposure-aware template, conditional on the period neighborhood.
    wt = 1 / s**2
    pivot = int(np.median(n))

    def fun(p, final=False):
        shift, drift, dur = p
        dp = drift / 40
        dt = shift - pivot * dp
        v = kernels(t, n, dur, 0.04, dt, dp, model)
        v = project(t, v, n)
        a = v * v * wt
        b = v * y * wt
        aa = a.sum()
        beta = b.sum() / aa
        if final:
            z = Y.copy()
            z["num"], z["den"] = b, a
            z["sap_num"] = -v * project(t, Y.a.values, n) * wt
            group = (
                z.groupby(["cycle", "q", "check"])[["num", "sap_num", "den"]]
                .sum()
                .reset_index()
            )
            group = group[group.den > 1.0e-10].copy()
            return dt, dp, dur, beta, aa**-0.5, group
        return -beta * np.sqrt(aa)

    init = [0.0, 0.0, h]
    if opt:
        res = minimize(
            fun,
            init,
            method="Nelder-Mead",
            bounds=[(-0.07, 0.07), (-0.14, 0.14), (0.05, 0.34)],
            options={
                "initial_simplex": np.vstack(
                    [init, np.array(init) + np.diag([0.013, 0.025, 0.031])]
                ),
                "xatol": 1e-7,
                "fatol": 1e-6,
            },
        )
        init = res.x
    return fun(init, True)


def summary(D):
    if len(D) < 2:
        return [len(D), *[np.nan] * 6]
    depth = D.num.sum() / D.den.sum()
    ap = D.sap_num.sum() / D.den.sum()
    se = D.den.sum() ** -0.5
    groups = D.groupby("q")[["num", "den"]].sum()
    w = (D.num.sum() - groups.num) / (D.den.sum() - groups.den)
    s = w.std(ddof=0) * np.sqrt(len(w) - 1)
    return [len(D), depth, se, depth / se, ap, s, (D.num > 0).sum()]


def main(root):
    X = pd.read_pickle(root / "x192.pkl")
    X = X[X.distance_ttv > 1.05]
    fits = []
    results = []
    for name, p, e, h in TRIALS:
        orig, _V = fit_events(X, p, e, h)
        if name == "B":
            orig.to_csv(HERE / "eventsB.csv", index=False, float_format="%.9g")
        Y = covered(X, p, e, h)
        # Fit the same local trends for all epochs within each setup.
        for mode, model, sub in [
            ("fixed", "trap", Y),
            ("profile", "trap", Y),
            ("limb", "chord", Y),
            ("in_window", "trap", Y[Y.cycle.isin(orig.cycle)]),
        ]:
            dt, dp, dur, _depth, _err, D = solve(sub, h, model, mode != "fixed")
            fits.append([name, mode, p + dp, e + dt, dur * 24, *summary(D)])
            if mode == "fixed":
                for label, mask in [
                    ("used", D.cycle.isin(orig.cycle)),
                    ("unused", ~D.cycle.isin(orig.cycle)),
                    ("train", ~D.check),
                    ("check", D.check),
                    ("even", D.cycle % 2 == 0),
                    ("odd", D.cycle % 2 == 1),
                    ("early", D.q <= 9),
                    ("late", D.q >= 10),
                ]:
                    results.append([name, label, *summary(D[mask])])
                D["used"] = D.cycle.isin(orig.cycle)
                D.to_csv(
                    HERE / f"influence{name}.csv", index=False, float_format="%.9g"
                )
    keys = ["n", "depth", "white_se", "white_ratio", "sap", "quarter_se", "positive"]
    F = pd.DataFrame(fits, columns=["signal", "fit", "days", "epoch", "hours", *keys])
    D = pd.DataFrame(results, columns=["signal", "subset", *keys])
    F.to_csv(HERE / "fits192.csv", index=False, float_format="%.11g")
    D.to_csv(HERE / "partition192.csv", index=False, float_format="%.9g")
    print(F.round(5).to_string(index=False))
    print(D.round(3).to_string(index=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
