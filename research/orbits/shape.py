"""Shape stress test for the 7.82 d train with small-planet disk models."""

import numpy as np
import pandas as pd
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import least_squares

from profile_fit import a, b, events, exp, series, trap

# Numerical constants in SI. See Myers+ 2021 and archived DR25 cumulative table.
SUN_GM = 1.3271244e20
RSUN = 6.957e8
REARTH = 6.371e6
MASS = {1.55: 1.684, 1.57: 1.85, 4.24: 2.018}
LIMB = {"koi": (0.3715, 0.2369), "myers": (0.5996, 0.0762)}


def scale(p, R):
    return (SUN_GM * MASS[R] * (p.p * 86400 / (2 * np.pi)) ** 2) ** (1 / 3) / (RSUN * R)


def shape(x, p, ratio, impact, R, ld, cad):
    grid = np.linspace(0, 0.3, 4097)
    u, v = LIMB[ld]
    scale_a = scale(p, R)
    angle = 2 * np.pi * grid / p.p
    z = np.hypot(scale_a * np.sin(angle), impact * np.cos(angle))
    k = ratio
    overlap = np.where(z < 1 - k, np.pi * k * k, 0.0)
    partial = (z >= 1 - k) & (z < 1 + k)
    t = z[partial]
    alpha = np.arccos(np.clip((t * t + k * k - 1) / (2 * t * k), -1, 1))
    beta = np.arccos(np.clip((t * t + 1 - k * k) / (2 * t), -1, 1))
    overlap[partial] = (
        k * k * (alpha - 0.5 * np.sin(2 * alpha)) + beta - 0.5 * np.sin(2 * beta)
    )
    # Small-planet approximation to the intensity at the eclipsed patch.
    mu = np.sqrt(1 - np.minimum(z, 1 - k / 3) ** 2)
    intensity = (1 - u * (1 - mu) - v * (1 - mu) ** 2) / (1 - u / 3 - v / 6)
    flux = overlap / np.pi * intensity * 1e6
    integral = cumulative_trapezoid(flux, grid, initial=0)
    d = exp[cad] / 2

    def at(t):
        return np.sign(t) * np.interp(abs(t), grid, integral)

    return (at(x + d) - at(x - d)) / (2 * d)


def stack(p, tag, method):
    E = list(events(series(p, tag, method), p, tag))
    data = []
    for j, (n, tc, q, x, w, Q, Y) in enumerate(E):
        data.append(
            np.column_stack(
                [np.full_like(x, n), np.full_like(x, j), x, w, Q, Y, np.full_like(x, q)]
            )
        )
    n, j, x, w, u, v, y, q = np.vstack(data).T
    j = j.astype(int)

    def residual(z):
        z = z * w
        return y + z - u * np.bincount(j, z * u)[j] - v * np.bincount(j, z * v)[j]

    return n, x, q, residual


def measure():
    table = []
    models = []
    for method in ["main", "sap"]:
        for tag in ["LC", "SC", "TESS"]:
            for p in [a, b]:
                _n, x, q, res = stack(p, tag, method)
                r0 = res(np.zeros_like(x))

                def free(z, p=p, res=res, x=x, tag=tag):
                    depth, h, ing, t = z
                    temp = type(p)(p.kic, p.t0, p.p, h / 24, ing, depth, p.code)
                    return res(depth * trap(x - t / 1440, temp, exp[tag]))

                t0 = [p.depth, p.h * 24, p.ingress, 0]
                bound = ([0, 2, 0.005, -45], [800, 8, 0.49, 45])
                fit = least_squares(free, t0, bounds=bound, x_scale="jac")
                flex = fit.fun
                dep, h, ing, t = fit.x
                table.append(
                    [
                        method,
                        tag,
                        p.code,
                        "trapezoid",
                        np.nan,
                        np.nan,
                        np.nan,
                        np.nan,
                        h,
                        ing,
                        dep,
                        t,
                        np.sum(r0 * r0 - flex * flex),
                        0,
                        np.nan,
                    ]
                )
                for ld, R in [
                    ("koi", 1.55),
                    ("myers", 1.55),
                    ("koi", 1.57),
                    ("koi", 4.24),
                ]:

                    def physical(theta, res=res, x=x, p=p, R=R, ld=ld, tag=tag):
                        k, impact, t = theta
                        return res(shape(x - t / 1440, p, k / 1000, impact, R, ld, tag))

                    def opt(impact, p=p, physical=physical):
                        init = [np.sqrt(p.depth), impact, 0]
                        return least_squares(
                            physical,
                            init,
                            bounds=([0.1, 0, -45], [50, 0.99, 45]),
                            x_scale=[10, 0.5, 10],
                            max_nfev=60,
                        )

                    out = min((opt(0.05), opt(0.7)), key=lambda z: z.cost)
                    k, impact, t = out.x
                    k /= 1000
                    h = (
                        24
                        * p.p
                        / np.pi
                        * np.arcsin(
                            np.sqrt(
                                ((1 + k) ** 2 - impact**2)
                                / (scale(p, R) ** 2 - impact**2)
                            )
                        )
                    )
                    ins = (
                        24
                        * p.p
                        / np.pi
                        * np.arcsin(
                            np.sqrt(
                                max(0, (1 - k) ** 2 - impact**2)
                                / (scale(p, R) ** 2 - impact**2)
                            )
                        )
                    )
                    dep = shape(np.array([0.0]), p, k, impact, R, ld, tag)[0]
                    delta = out.fun**2 - flex**2
                    per_group = np.array([np.sum(delta[q == j]) for j in np.unique(q)])
                    noise = np.sqrt(np.var(per_group, ddof=1) * len(per_group))
                    table.append(
                        [
                            method,
                            tag,
                            p.code,
                            ld,
                            R,
                            k,
                            k * R * RSUN / REARTH,
                            impact,
                            h,
                            (h - ins) / (2 * h),
                            dep,
                            t,
                            np.sum(r0 * r0 - out.fun**2),
                            np.sum(delta),
                            noise,
                        ]
                    )
                    if method == "main" and ld == "koi" and R == 1.55:
                        tgrid = np.linspace(-5, 5, 121)
                        circ = shape((tgrid - t / 60) / 24, p, k, impact, R, ld, tag)
                        depth0, H, frac, shift = fit.x
                        tr = type(p)(p.kic, p.t0, p.p, H / 24, frac, depth0, p.code)
                        flexcurve = depth0 * trap(
                            (tgrid - shift / 60) / 24, tr, exp[tag]
                        )
                        for idx, xg in enumerate(tgrid):
                            models.append([p.code, tag, xg, circ[idx], flexcurve[idx]])
    frame = pd.DataFrame(
        table,
        columns=[
            "method",
            "cadence",
            "koi",
            "model",
            "rstar",
            "ratio",
            "rearth",
            "impact",
            "duration_hr",
            "ingress_frac",
            "depth_ppm",
            "shift_min",
            "gain",
            "delta_chi2",
            "group_scatter",
        ],
    )
    frame["mstar"] = frame.rstar.map(MASS)
    frame.to_csv("shapes.csv", index=False, float_format="%.8g")
    pd.DataFrame(
        models, columns=["koi", "cadence", "hour", "circular", "flexible"]
    ).to_csv("profiles.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    measure()
