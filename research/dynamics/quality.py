"""Detector-coordinate contamination diagnostics, gap checks and event checks."""

import numpy as np
import pandas as pd
from astropy.io import fits

from calibration import fix_planet
from individual import DT, groups, mean_shape
from obtain import D
from photometry import near
from pulsator import whiten
from waveform import residual


def channels():
    cols = ["MOM_CENTR1", "MOM_CENTR2", "POS_CORR1", "POS_CORR2", "SAP_BKG"]
    a = []
    for r in pd.read_csv("products.csv").itertuples():
        if r.kic != 11013201 or "llc" not in r.file:
            continue
        with fits.open(D / r.file) as f:
            z = f[1].data
            j = (z["SAP_QUALITY"] == 0) & np.isfinite(
                z["TIME"] + z["PDCSAP_FLUX"] + z["SAP_FLUX"]
            )
            a.append(np.column_stack([z[k][j] for k in cols]))
    return np.vstack(a).astype(float)


def examine():
    data = whiten()
    t, y, m, _m1, _e, _q, _c, o, ps = data
    aux = channels()
    assert len(aux) == len(t)
    targets = pd.read_csv("shapes.csv").query("method=='main'").set_index("koi")
    out = []
    for u in ps:
        target = fix_planet(u, targets.loc[u.KOI])
        samples = []
        for row in groups(data, u):
            f = mean_shape(
                near(t[row["j"]], target),
                target.h,
                targets.loc[u.KOI, "ingress"],
                0.26,
                DT,
            )
            x = row["x"]
            A = aux[row["j"]]
            j = np.all(np.isfinite(A), axis=1)
            if sum(j) < 30:
                continue
            V = np.column_stack((np.ones_like(x), x, x * x))
            # Conditional, in-aperture centroid shift in pixel coordinates.
            trend = np.column_stack((V, A[:, 2:4]))
            z = residual(trend[j], f[j])
            v = residual(V[j], f[j])
            if z @ z < 1.5:
                continue
            samples.append(
                [
                    int(row["quarter"]) % 4,
                    *list(z @ A[j, :2] / (z @ z) * 1e6),
                    v @ A[j, -1] / (v @ v),
                ]
            )
        d = pd.DataFrame(
            samples,
            columns=["season", "d_column_micro_px", "d_row_micro_px", "background_e_s"],
        )
        for key, g in d.groupby("season"):
            for label in d.columns[1:]:
                x = g[label].values
                mad = 1.4826 * np.median(abs(x - np.median(x)))
                a = x[abs(x - np.median(x)) <= 5 * mad]
                out.append(
                    {
                        "koi": u.KOI,
                        "season": key,
                        "component": label,
                        "n": len(x),
                        "kept": len(a),
                        "median": np.median(x),
                        "trimmed_mean": a.mean(),
                        "se": a.std(ddof=1) / np.sqrt(len(a)),
                    }
                )
    pd.DataFrame(out).to_csv("centroids.csv", index=False, float_format="%.7g")
    a = []
    df = pd.read_csv("extra_peaks.csv")
    for k in (
        df[(df.kic == 11013201) & (df.sign == 1) & (df.period > 30)]
        .head(4)
        .itertuples()
    ):
        for i in range(12):
            center = k.epoch + i * k.period
            if center > max(t) + 0.5:
                break
            dx = t - center
            mid = abs(dx) < k.duration / 48
            inside = mid & o
            left = (dx < -k.duration / 48) & (dx > -k.duration / 16) & o
            right = (dx > k.duration / 48) & (dx < k.duration / 16) & o
            if not np.any(inside):
                continue
            a.append(
                {
                    "period": k.period,
                    "center": center,
                    "n_in": sum(inside),
                    "n_left": sum(left),
                    "n_right": sum(right),
                    "known_masked": sum(mid & ~o),
                    "mean_ppm": np.mean((y - m)[inside]),
                    "known_min_d": min(abs(near(center, v)) for v in ps),
                }
            )
    pd.DataFrame(a).to_csv("long_events.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    examine()
