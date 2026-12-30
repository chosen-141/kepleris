"""Leave one Kepler quarter out of the circular shape and inclination comparison."""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from shape import REARTH, RSUN, a, b, scale, shape, stack


def fit(data, p, omit, impact=None):
    _, x, q, res = data
    keep = q != omit

    def error(z):
        k, t = z[0], z[-1]
        B = z[1] if impact is None else impact
        return res(shape(x - t / 1440, p, k / 1000, B, 1.55, "koi", "LC"))

    def target(z):
        return error(z)[keep]

    if impact is None:
        init = [np.sqrt(p.depth), 0.6 if p == a else 0.12, 0]
        out = least_squares(
            target,
            init,
            bounds=([0.1, 0.0, -45], [50, 0.99, 45]),
            x_scale=[10, 0.5, 10],
            max_nfev=65,
        )
    else:
        out = least_squares(
            target,
            [np.sqrt(p.depth), 0.0],
            bounds=([0.1, -45], [50, 45]),
            x_scale=[10, 10],
            max_nfev=65,
        )
    return out.x, error(out.x)[~keep]


def assess():
    rows = []
    for method in ["main", "sap"]:
        A = stack(a, "LC", method)
        B = stack(b, "LC", method)
        for omit in np.unique(B[2]):
            outer, _ = fit(A, a, omit)
            fixed = outer[1] * scale(b, 1.55) / scale(a, 1.55)
            free, v = fit(B, b, omit)
            aligned, u = fit(B, b, omit, impact=fixed)
            k = free[0] / 1000
            h = (
                24
                * b.p
                / np.pi
                * np.arcsin(
                    np.sqrt(
                        ((1 + k) ** 2 - free[1] ** 2)
                        / (scale(b, 1.55) ** 2 - free[1] ** 2)
                    )
                )
            )
            rows.append(
                [
                    method,
                    omit,
                    outer[1],
                    fixed,
                    free[1],
                    k * 1.55 * RSUN / REARTH,
                    h,
                    free[2],
                    aligned[1],
                    np.sum(u * u - v * v),
                ]
            )
    df = pd.DataFrame(
        rows,
        columns=[
            "method",
            "excluded",
            "b_outer",
            "b_aligned",
            "b_free",
            "rearth",
            "duration",
            "shift_free",
            "shift_aligned",
            "withheld_gain",
        ],
    )
    df.to_csv("shape_delete.csv", index=False, float_format="%.9g")
    for kind, f in df.groupby("method"):
        print(
            kind,
            len(f),
            f.rearth.min(),
            f.rearth.max(),
            f.rearth.std(ddof=0) * np.sqrt(len(f) - 1),
            f.withheld_gain.sum(),
            (f.withheld_gain > 0).sum(),
            f.withheld_gain.std() * np.sqrt(len(f)),
        )


if __name__ == "__main__":
    assess()
