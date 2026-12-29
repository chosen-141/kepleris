"""Blocked prediction comparison of empirical pulse trains and fading visibility models."""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from columns import P, Q, R

models = [
    "one",
    "one_limb",
    "two",
    "two_limb",
    "two_period",
    "two_limb_period",
    "power",
    "power_limb",
    "three_fixed",
    "three_free",
    "three_equal",
    "three",
    "three_skew",
    "three_impulsive",
]


def problem(t, y, group, name):
    init = ["base", "slope"]
    bounds = [
        [
            np.clip(np.median(y[(abs(t - 148 - group * P) > 140)]), -0.12, 0.12),
            -0.2,
            0.2,
        ],
        [0, -0.10, 0.10],
    ]

    def add(n, x, lo, hi):
        init.append(n)
        bounds.append([x, lo, hi])

    if name.startswith("three"):
        for j, m in enumerate([2, 0.2, 0.06]):
            add(f"a{j}", m, 0, 2 * m)
            if j == 0 or name not in ["three_fixed", "three_free"]:
                add(f"center{j}", 148 + j * P, 148 + j * P - 90, 148 + j * P + 90)
            if name == "three_free" and j == 0:
                add("period", P, 320, 435)
            if name not in ["three_equal", "three_fixed", "three_free"] or j == 0:
                add(f"width{j}", 60, 10, (65 if name == "three_impulsive" else 140))
            if name in ["three_skew", "three_impulsive"]:
                add(f"fall{j}", 70, 10, 260)
    else:
        add("shift", 20, -75, 75)
        add("b", 0.55, -0.5, 1.6)
        if "limb" in name:
            add("u", 0.5, 0, 1)
        if "period" in name:
            add("period", P, 320, 435)
        add("a", 2, 0.05, 6)
        if name.startswith("power"):
            add("t0", 200, 5, 2000)
            add("alpha", 3, 0.5, 12)
        else:
            add("tau", 120, 20, 250 if name.startswith("two") else 2000)
            if name.startswith("two"):
                add("a2", 0.4, 0, 4)
                add("tau2", 400, 250, 3000)

    def model(z):
        p = dict(zip(init, z))
        f = p["base"] + p["slope"] * (t - 500) / 500
        if name.startswith("three"):
            for j in range(3):
                w = p.get(f"width{j}", p["width0"])
                dt = t - p.get(f"center{j}", p["center0"] + p.get("period", P) * j)
                fall = p.get(f"fall{j}", w)
                if name == "three_impulsive":
                    # Sharp peak with exponential rise on the left and exponential decay on the right.
                    shape = np.exp(np.minimum(dt / w, -dt / fall))
                else:
                    shape = np.exp(-0.5 * (dt / np.where(dt > 0, fall, w)) ** 2)
                f = f + p[f"a{j}"] * shape
            return f
        mu = np.clip(
            (np.cos(2 * np.pi * (t - 148 - p["shift"]) / p.get("period", P)) + p["b"])
            / (1 + p["b"]),
            0,
            1,
        )
        visibility = mu * (1 - p.get("u", 0) * (1 - mu))
        if name.startswith("power"):
            env = p["a"] * ((t + p["t0"]) / (148 + p["t0"])) ** (-p["alpha"])
        else:
            env = p["a"] * np.exp(-(t - 148) / p["tau"])
            if name.startswith("two"):
                env = env + p["a2"] * np.exp(-(t - 148) / p["tau2"])
        return f + visibility * env

    return model, init, np.array(bounds).T


def fit(t, y, j, name):
    model, init, (start, lo, hi) = problem(t, y, j, name)
    scale = np.array([2, 0.2, 0.06])[j]

    def train(mask):
        def loss(z):
            return ((model(z) - y) / scale)[mask]

        guess = start.copy()
        edge = mask & (np.abs(t - 148 - j * P) > 140)
        guess[0] = np.clip(np.median(y[edge]), -0.12, 0.12) if edge.any() else 0.0
        sol = least_squares(
            loss, guess, bounds=(lo, hi), x_scale="jac", max_nfev=700, ftol=1e-7
        )
        assert sol.success
        return sol.x, model(sol.x)

    pars, sm = train(np.ones(len(t), bool))
    scores = []
    for minutes in [30, 60, 90]:
        # Interleaved blocks of the indicated size, fixed fold membership.
        fold = np.floor((t - 15) / minutes).astype(int) % 6
        pred = np.empty(len(t))
        for h in range(6):
            _, f = train(fold != h)
            pred[fold == h] = f[fold == h]
        scores.append(np.sqrt(np.mean(((pred - y) / scale) ** 2)))
    return dict(zip(init, pars)), sm, scores, np.sqrt(np.mean(((sm - y) / scale) ** 2))


def run():
    K = pd.read_csv(Q / "profile.csv")
    rows = []
    for key in ["pdc20", "sap20", "pdc120", "sap120"]:
        t = K[key + "_dt"].to_numpy()
        y = K[key + "_flux"].to_numpy()
        g = (
            (t >= 15)
            & (t < 1080)
            & np.isfinite(t + y)
            & (K[key + "_n"].to_numpy() >= (7 if "120" not in key else 1))
        )
        t, y = t[g], y[g]
        j = np.rint((t - 148) / P).astype(int)
        table = {"min": t, "y": y, "cycle": j}
        for m in models:
            pars, Y, cvs, err = fit(t, y, j, m)
            rows.append(
                dict(
                    channel=key,
                    model=m,
                    n=len(t),
                    parameters=len(pars),
                    rms=err,
                    cv30=cvs[0],
                    cv60=cvs[1],
                    cv90=cvs[2],
                    **pars,
                )
            )
            table[m] = Y
            print(key, m, np.round([err, *cvs], 4), flush=True)
        if key == "pdc20":
            pd.DataFrame(table).to_csv(R / "fits.csv", index=False, float_format="%.8g")
    pd.DataFrame(rows).to_csv(R / "models.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    run()
