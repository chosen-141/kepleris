"""Stress tests withholding whole rotations and changing relative noise weights."""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from models import problem
from columns import R, Q, P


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
        for m in ["one_limb", "two_limb", "two_limb_period", "power_limb"]:
            model, names, (z, lo, hi) = problem(t, y, j, m)
            for exponent in [1.0, 0.5, 0.0]:
                for omit in [2, 1, 0, -1]:
                    fit = j != omit
                    scale = np.array([2, 0.2, 0.06])[j]

                    def loss(x):
                        return ((model(x) - y) / scale**exponent)[fit]

                    # No target values in initialization when withholding a full crest.
                    start = z.copy()
                    start[0] = 0.0
                    sol = least_squares(
                        loss, start, bounds=(lo, hi), x_scale="jac", max_nfev=1000
                    )
                    assert sol.success
                    par = dict(zip(names, sol.x))
                    v = model(sol.x)
                    err = (
                        np.sqrt(np.mean(((y - v) / scale)[~fit] ** 2))
                        if omit >= 0
                        else np.sqrt(np.mean(((y - v) / scale) ** 2))
                    )

                    def amplitude(a):
                        r = a[j == omit]
                        return np.percentile(r, 90) - np.percentile(r, 10)

                    ratio = amplitude(v) / amplitude(y) if omit >= 0 else np.nan
                    rows.append(
                        [
                            key,
                            m,
                            exponent,
                            omit,
                            err,
                            ratio,
                            *[
                                par.get(x, np.nan)
                                for x in ["b", "u", "tau", "tau2", "alpha", "period"]
                            ],
                        ]
                    )
    G = pd.DataFrame(
        rows,
        columns="channel model exponent omit rms range_ratio b u tau tau2 alpha period".split(),
    )
    G.to_csv(R / "prediction.csv", index=False, float_format="%.8g")
    print(G.query('channel=="pdc20" and exponent==1').round(4).to_string(index=False))
    print(
        G.query("omit==2 and exponent==1")
        .groupby("model")[["rms", "range_ratio"]]
        .agg(["min", "max"])
        .round(4)
        .to_string()
    )


if __name__ == "__main__":
    run()
