"""Stellar frequency combinations and the short-period BLS residuals."""

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from pulsator import myers, whiten


def fit_one(t, y, f):
    A = np.column_stack([np.cos(2 * np.pi * t * f), np.sin(2 * np.pi * t * f)])
    w = np.linalg.lstsq(A, y, rcond=None)[0]
    return w, A @ w


def refine(t, y, f):
    def error(z):
        _b, p = fit_one(t, y, z)
        return -p @ p

    coarse = f + np.linspace(-0.004, 0.004, 101)
    seed = coarse[np.argmin([error(x) for x in coarse])]
    return minimize_scalar(
        error,
        bounds=(seed - 0.00012, seed + 0.00012),
        method="bounded",
        options={"xatol": 1.0e-11},
    ).x


def run():
    out = []
    tests = []
    for model, kw in [
        ("PDC", {}),
        ("SAP", {"source": "SAP_FLUX"}),
        ("long", {"n": 24, "drift": 12, "days": 18}),
    ]:
        t, y, m, _, _e, _q, _c, o, _ps = whiten(**kw)
        use = o & (abs(y - m) < 260)
        early = use & (t < 865)
        late = use & (t >= 865)
        true = [refine(t[early], y[early], h) for h in myers[:3]]
        print(model, true)
        comb = []
        for i, x in enumerate(true):
            comb.append(("twice" + str(i), 2 * x))
            for j, z in enumerate(true[:i]):
                comb.extend([(f"difference{j}{i}", abs(x - z)), (f"sum{j}{i}", x + z)])
        for test, f in comb:
            g = y - m
            b, _a = fit_one(t[early], g[early], f)
            w, _p = fit_one(t[late], g[late], f)
            pred = b[0] * np.cos(2 * np.pi * t[late] * f) + b[1] * np.sin(
                2 * np.pi * t[late] * f
            )
            gain = (g[late] @ g[late]) - np.sum((g[late] - pred) ** 2)
            out.append(
                {
                    "model": model,
                    "test": test,
                    "p0": true[0],
                    "p1": true[1],
                    "p2": true[2],
                    "frequency": f,
                    "early_ppm": np.linalg.norm(b),
                    "late_ppm": np.linalg.norm(w),
                    "cosine": b @ w / np.linalg.norm(b) / np.linalg.norm(w),
                    "late_gain": gain / (g[late] @ g[late]),
                }
            )
        for j, row in (
            pd.read_csv("extra_peaks.csv")
            .query("kic==11013201 and period<30")
            .iterrows()
        ):
            tag = "parent_difference" if row.period < 1 else "other_peak"
            f = (
                abs(true[0] - true[1])
                if row.period < 1
                else refine(t[early], (y - m)[early], 0.93563)
            )
            y1 = y - m
            w, _ = fit_one(t[early], y1[early], f)
            pred = w[0] * np.cos(2 * np.pi * t * f) + w[1] * np.sin(2 * np.pi * t * f)
            ix = (
                np.abs((t - row.epoch + row.period / 2) % row.period - row.period / 2)
                < row.duration / 48
            )

            def contrast(mask, z, ix=ix):
                return np.mean(z[mask & ~ix]) - np.mean(z[mask & ix])

            tests.append(
                {
                    "model": model,
                    "period": row.period,
                    "test": tag,
                    "frequency": f,
                    "early_ppm": contrast(early, y1),
                    "late_ppm": contrast(late, y1),
                    "clean_early": contrast(early, y1 - pred),
                    "clean_late": contrast(late, y1 - pred),
                }
            )
        pd.DataFrame(out).to_csv("combinations.csv", index=False, float_format="%.10g")
        pd.DataFrame(tests).to_csv("notch.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    run()
