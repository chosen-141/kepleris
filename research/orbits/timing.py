"""Template timing using flux likelihoods on a sub-cadence shift grid."""

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from profile_fit import a, b, c, events, exp, series, trap


def grid(E, p, tag, span=65):
    r = np.arange(-span, span + 1, dtype=float)
    v = []
    for n, tc, q, x, w, Q, Y in E:
        F = -trap(x[None, :] - r[:, None] / 1440, p, exp[tag]) * w
        F -= F @ Q @ Q.T
        v.append([F @ Y, np.sum(F * F, axis=1)])
    return np.array(v)


def interpolate(V, t):
    k = V.shape[2] // 2
    j = np.clip(np.rint(t).astype(int) + k, 1, 2 * k - 1)
    u = t - j + k
    i = np.arange(len(t))
    z = V[i, :, j]
    dl = V[i, :, j - 1] - z
    dr = V[i, :, j + 1] - z
    return z + 0.5 * u[:, None] * (dr - dl + u[:, None] * (dr + dl))


def fit(V, X, groups, start=None, selected=None):
    if selected is None:
        selected = np.ones(len(X), dtype=bool)
    codes = np.unique(groups[selected])
    masks = [(groups == k) & selected for k in codes]

    def func(theta):
        delta = X @ theta
        if np.max(abs(delta)) > V.shape[2] // 2 - 2:
            return 1.0e6 + np.sum(theta**2)
        B = interpolate(V, delta)
        score = 0
        for m in masks:
            g, h = B[m].sum(axis=0)
            score += g * g / h
        return -score

    n = X.shape[1]
    start = np.zeros(n) if start is None else start
    v = minimize(func, start, method="BFGS", tol=1.0e-4)
    return v.x, -v.fun


def ephemeris():
    results = []
    jack = []
    for method in ["main", "sap"]:
        for p in [a, b]:
            E = []
            W = []
            tags = []
            sectors = []
            for campaign, tag in enumerate(["LC", "TESS"]):
                e = list(events(series(p, tag, method), p, tag))
                W.append(grid(e, p, tag, 110))
                E.extend(e)
                tags.extend([campaign] * len(e))
                sectors.extend([k[2] + 100 * campaign for k in e])
            V = np.concatenate(W, axis=0)
            groups = np.array(tags)
            idx = np.array(sectors)
            n = np.array([k[0] for k in E])
            X = np.column_stack([np.ones_like(n), n / 100])
            for mode in ["Kepler", "TESS", "combined"]:
                selected = (
                    groups == 0
                    if mode == "Kepler"
                    else (groups == 1 if mode == "TESS" else groups >= 0)
                )
                A = X[:, :1] if mode == "TESS" else X
                theta, gain = fit(V, A, groups, selected=selected)
                if mode == "TESS":
                    options = [
                        fit(V, A, groups, start=[s], selected=selected)
                        for s in [-55, 45, 85]
                    ]
                    theta, gain = max([(theta, gain)] + options, key=lambda k: k[1])
                sample = []
                for code in np.unique(idx[selected]):
                    coef, _score = fit(V, A, groups, theta, selected & (idx != code))
                    sample.append(coef)
                    jack.append(
                        [
                            method,
                            p.code,
                            mode,
                            code,
                            coef[0],
                            coef[1] * 0.6 if mode != "TESS" else np.nan,
                        ]
                    )
                sample = np.asarray(sample)
                se = np.std(sample, axis=0) * np.sqrt(len(sample) - 1)
                period = p.p + theta[1] / 144000 if mode != "TESS" else np.nan
                results.append(
                    [
                        method,
                        p.code,
                        mode,
                        selected.sum(),
                        len(sample),
                        theta[0],
                        se[0],
                        p.t0 + theta[0] / 1440,
                        period,
                        se[1] * 0.6 if mode != "TESS" else np.nan,
                        theta[1] * 0.6 if mode != "TESS" else np.nan,
                        gain,
                    ]
                )
    cols = [
        "method",
        "koi",
        "mode",
        "n",
        "groups",
        "shift_min",
        "shift_se_min",
        "t0_bkjd",
        "period",
        "period_se_s",
        "delta_period_s",
        "gain",
    ]
    out = pd.DataFrame(results, columns=cols)
    pd.DataFrame(
        jack,
        columns=["method", "koi", "mode", "omitted", "shift_min", "delta_period_s"],
    ).to_csv("timing_delete.csv", index=False, float_format="%.8g")
    out.to_csv("timing.csv", index=False, float_format="%.13g")
    print(out.to_string(), flush=True)


def secondary():
    # Fit an explicit raw flux model at the previously selected period.
    out = []
    for method in ["main", "sap"]:
        for tag in ["LC", "SC"]:
            E = list(events(series(c, tag, method), c, tag))
            V = grid(E, c, tag)
            _n, t, q = np.array([e[:3] for e in E]).T
            X = np.column_stack([np.ones_like(t), (t - 850) / 650])
            groups = np.ones(len(t))
            base, score = fit(V, X, groups)
            for clock in [203.896454, 372.53 / 2, 166.8]:
                phi = 2 * np.pi * (t - 850) / clock
                Z = np.column_stack([X, np.sin(phi), np.cos(phi)])
                theta, gain = fit(V, Z, groups, np.r_[base, 0.0, 0.0])
                if tag == "LC":
                    draws = [fit(V, Z, groups, theta, q != j)[0] for j in np.unique(q)]
                    jack = np.asarray(draws)
                    amp = np.linalg.norm(jack[:, 2:], axis=1)
                    se = np.std(amp) * np.sqrt(len(amp) - 1)
                else:
                    se = np.nan
                out.append(
                    [
                        method,
                        tag,
                        clock,
                        len(t),
                        *theta,
                        np.linalg.norm(theta[2:]),
                        se,
                        gain - score,
                    ]
                )
    pd.DataFrame(
        out,
        columns=[
            "method",
            "cadence",
            "clock",
            "n",
            "offset_min",
            "slope",
            "sin",
            "cos",
            "amp_min",
            "jack_se",
            "gain",
        ],
    ).to_csv("ttv1739.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    ephemeris()
    secondary()
