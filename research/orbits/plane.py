"""Conditional coplanarity and a fixed-template TESS prediction."""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from independent import p_sign
from shape import REARTH, RSUN, a, b, scale, shape, stack


def assess():
    df = pd.read_csv("shapes.csv")
    out = []
    follow = []
    for method in ["main", "sap"]:
        for tag in ["LC", "SC"]:
            _n, x, q, res = stack(b, tag, method)
            primary = df[
                (df.koi == 972.01)
                & (df.cadence == tag)
                & (df.method == method)
                & (df.model != "trapezoid")
            ]
            for r in primary.itertuples():
                R = r.rstar
                alt = df[
                    (df.koi == 972.02)
                    & (df.cadence == tag)
                    & (df.method == method)
                    & (df.model == r.model)
                    & (df.rstar == R)
                ].iloc[0]
                B = r.impact * scale(b, R) / scale(a, R)

                def physical(z, res=res, x=x, B=B, R=R, r=r, tag=tag):
                    k, t = z
                    return res(shape(x - t / 1440, b, k / 1000, B, R, r.model, tag))

                def free(z, res=res, x=x, R=R, r=r, tag=tag):
                    k, impact, t = z
                    return res(
                        shape(x - t / 1440, b, k / 1000, impact, R, r.model, tag)
                    )

                fit = least_squares(
                    physical,
                    [alt.ratio * 1000, alt.shift_min],
                    bounds=([0.1, -45], [50, 45]),
                    x_scale=[10, 10],
                )
                k, t = fit.x
                k /= 1000
                h = (
                    24
                    * b.p
                    / np.pi
                    * np.arcsin(
                        np.sqrt(((1 + k) ** 2 - B**2) / (scale(b, R) ** 2 - B**2))
                    )
                )
                free0 = free([alt.ratio * 1000, alt.impact, alt.shift_min])
                dd = fit.fun**2 - free0**2
                vals = np.array([dd[q == j].sum() for j in np.unique(q)])
                alpha = np.degrees(np.arccos(r.impact / scale(a, R)))
                beta = np.degrees(np.arccos(alt.impact / scale(b, R)))
                noise = np.sqrt(np.var(vals, ddof=1) * len(vals))
                out.append(
                    [
                        method,
                        tag,
                        r.model,
                        R,
                        alpha,
                        beta,
                        B,
                        alt.impact,
                        h,
                        k * R * RSUN / REARTH,
                        dd.sum(),
                        noise,
                        (vals > 0).sum(),
                        len(vals),
                    ]
                )
                if tag != "LC":
                    continue
                _, xt, qt, rt = stack(b, "TESS", method)
                base = rt(np.zeros_like(xt))
                for label, k2, B2, t2 in [
                    ("free", alt.ratio, alt.impact, alt.shift_min),
                    ("aligned", k, B, t),
                ]:
                    # No amplitude or timing fit when evaluating predictive gain.
                    signature = shape(xt - t2 / 1440, b, k2, B2, R, r.model, "TESS")
                    err = rt(signature)
                    shape_t = base - err
                    g = base * shape_t
                    h = shape_t**2
                    G = np.array([g[qt == j].sum() for j in np.unique(qt)])
                    H = np.array([h[qt == j].sum() for j in np.unique(qt)])
                    amp = g.sum() / h.sum()
                    se = (
                        np.linalg.norm(G - amp * H)
                        / h.sum()
                        * np.sqrt(len(H) / (len(H) - 1))
                    )
                    follow.append(
                        [
                            method,
                            r.model,
                            R,
                            label,
                            signature.max(),
                            2 * g.sum() - h.sum(),
                            amp,
                            se,
                            p_sign(G),
                            np.sum(2 * G > H),
                            len(G),
                        ]
                    )
    pd.DataFrame(
        out,
        columns=[
            "method",
            "cadence",
            "limb",
            "rstar",
            "i_outer",
            "i_inner",
            "b_aligned",
            "b_free",
            "dur_aligned",
            "rearth_aligned",
            "delta_chi2",
            "quarter_noise",
            "prefer_free",
            "groups",
        ],
    ).to_csv("plane.csv", index=False, float_format="%.9g")
    pd.DataFrame(
        follow,
        columns=[
            "method",
            "limb",
            "rstar",
            "geometry",
            "predicted_peak",
            "gain_fixed",
            "ratio",
            "ratio_se",
            "p_sign",
            "improved",
            "sectors",
        ],
    ).to_csv("predictions.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    assess()
