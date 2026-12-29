"""Hausdorff moment inequalities for co-rotating nonnegative, exponentially fading components."""

from pathlib import Path
import sys
import pandas as pd
import numpy as np
from astropy.io import fits
from columns import P, EPOCH, R, files


def step_bounds(a, b, c):
    # If m_k=F_k/A=E[x**k] for a positive distribution of survival factors in [0,1].
    # Lower limits by log-convexity. Upper limits from E[(1-x)*(x-d)**2]>=0,
    # d=(m1-m2)/(1-m1). A 2-point distribution on (d,1) attains the upper limit
    # for every k>=3 by quadratic Hermite interpolation of x**k.
    m1 = b / a
    m2 = c / a
    if not m1 * m1 <= m2 <= m1 <= 1:
        return [np.nan] * 6
    d = (m1 - m2) / (1 - m1)
    p = (m1 - d) / (1 - d)
    return [
        -P / np.log(d),
        -P / np.log(m2 / m1),
        b * (c / b) ** 2,
        a * (p + (1 - p) * d**3),
        b * (c / b) ** 3,
        a * (p + (1 - p) * d**4),
    ]


def conditional(a, b, c, e):
    # Given E too, PSD constraints from E[(alpha+beta*x+gamma*x²)²]>=0
    # and E[x*(1-x)*(alpha+beta*x)²]>=0 constrain D.
    m, n, o = b / a, c / a, e / a
    if not step_bounds(a, b, c)[4] <= e <= step_bounds(a, b, c)[5]:
        return [np.nan] * 8
    delta = np.sqrt((n - m * m) * (o - n * n))
    low, high = np.sort(np.roots([1, -m - n, n * n + (m - n) * o]))
    bound1, bound2 = max(m * n - delta, low) * a, min(m * n + delta, high) * a
    # Select extremizer at upper Hankel limit (2 exponential components).
    s = delta / (n - m * m)
    u, v = np.sort(np.roots([1, -s, s * m - n]))
    p = (m - u) / (v - u)
    assert 0 <= u <= v <= 1 and 0 <= p <= 1
    pred = a * ((1 - p) * u ** np.arange(8) + p * v ** np.arange(8))
    assert np.allclose(pred[[0, 1, 2, 3, 4]], [a, b, c, bound2, e])
    return [bound1, bound2, -P / np.log(u), -P / np.log(v), p, *pred[5:]]


def controls(F, a, b, c):
    # Triplets must be consecutive (gaps cannot connect distinct data strips).
    k = np.arange(F.index.min(), F.index.max() - 1)
    k = k[(k <= -3) | (k >= 8)]
    z = np.array([F.reindex(k + i) for i in [0, 1, 2]]).T
    z = z[np.isfinite(z).all(1)]
    alt = np.array([a, b, c]) - z
    ratios = alt[:, 0] * alt[:, 2] / alt[:, 1] ** 2
    abc = F.reindex([4, 5, 6]).mean()
    return [
        len(z),
        ratios.min(),
        ratios.max(),
        np.sum(ratios <= 1),
        abc,
        np.sum(z.mean(1) >= abc),
    ]


def mean_contrasts(t, z, w, lo, hi):
    d = (t - 148) / P
    k = np.floor(d + 0.5).astype(int)
    phase = (d - k) * P
    n = 120 if len(t) < 20000 else 20
    b = pd.DataFrame(dict(y=z, k=k))

    def ave(s, width):
        r = b[s].groupby("k").y
        return r.mean().where(r.size() >= 0.8 * width * 60 / n)

    return ave(abs(phase) < w, 2 * w) - ave((phase >= lo) & (phase < hi), hi - lo)


def run(base, fast):
    out = []
    series = []
    for sec, step, path in files(base, fast):
        if sec != 104:
            continue
        with fits.open(path) as h:
            H = h[1].data
            g = (H["QUALITY"] == 0) & np.isfinite(
                H["TIME"] + H["SAP_FLUX"] + H["PDCSAP_FLUX"]
            )
            t = (H["TIME"][g] - EPOCH[104]) * 1440
            for flux in ["PDCSAP_FLUX", "SAP_FLUX"]:
                z = H[flux][g].astype("f8")
                z = z / np.median(z[(t > -120) & (t < -15)]) - 1
                for w in [30, 60, 90]:
                    for lo, hi in [(140, 180), (155, 185)]:
                        C = mean_contrasts(t, z, w, lo, hi)
                        nearby = C[(C.index < 0) | (C.index >= 8)].dropna()
                        offset = nearby.median()
                        F = C - offset
                        a, b, c, d, e, f, g2, h2 = F.reindex(range(8))
                        noise = nearby - offset
                        mad = 1.4826 * np.median(abs(noise))
                        tau1, tau2, l3, u3, l4, u4 = step_bounds(a, b, c)
                        out.append(
                            [
                                flux,
                                step,
                                w,
                                lo,
                                hi,
                                offset,
                                len(noise),
                                mad,
                                a,
                                b,
                                c,
                                a * c / b**2,
                                b / a,
                                c / b,
                                tau1,
                                tau2,
                                l3,
                                u3,
                                d,
                                l4,
                                u4,
                                e,
                                f,
                                g2,
                                h2,
                                np.sum(noise >= e),
                                *conditional(a, b, c, e),
                                *controls(F, a, b, c),
                            ]
                        )
                        if w == 60 and lo == 155:
                            for k, m in F.reindex(
                                np.arange(F.index.min(), F.index.max() + 1)
                            ).items():
                                series.append([flux, step, k, m])
    v = pd.DataFrame(
        out,
        columns="channel cadence_s width trough_start trough_end median_control controls robust_sd A B C C_factor B_over_A C_over_B fast_upper_min slow_lower_min D_lower D_upper D E_lower E_upper E F G H ge_E D_cond_low D_cond_high tau_fast_cond tau_slow_cond slow_fraction_cond F_pred G_pred H_pred control_triplets min_factor max_factor at_most_one EFG EFG_ge".split(),
    )
    v.to_csv(R / "bounds.csv", index=False, float_format="%.9g")
    pd.DataFrame(series, columns=["channel", "cadence_s", "cycle", "contrast"]).to_csv(
        R / "contrasts.csv", index=False, float_format="%.9g"
    )
    print(v.query("width==60 and trough_start==155").T.round(6).to_string())
    print(
        v[
            [
                "C_factor",
                "B_over_A",
                "C_over_B",
                "fast_upper_min",
                "slow_lower_min",
                "D_lower",
                "D_upper",
                "E_lower",
                "E_upper",
                "E",
                "robust_sd",
            ]
        ]
        .agg(["min", "max"])
        .round(6)
        .to_string()
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
