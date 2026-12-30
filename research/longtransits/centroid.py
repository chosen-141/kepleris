"""Calibrate centroid shifts against nearby template placements and transits of known planets."""

import numpy as np
import pandas as pd
from astropy.io import fits

from acquire import search
from revisit import shape
from scan import DT, distance, load, load_catalog, medstd


def fit_event(U, m, e, h, span=1.8):
    a, b = np.searchsorted(U[0], [e - span * h, e + span * h])
    if b - a < 1.8 * h / DT:
        return None
    x, y, s, q, cx, cy, bg, dx, dy, cad = U[:, a:b][:, m[a:b]]
    if not len(x):
        return None
    x = (x - e) / h
    if (abs(x) < 0.5).sum() < 0.6 * h / DT or min(
        (x < -0.6).sum(), (x > 0.6).sum()
    ) < 0.43 * h / DT:
        return None
    if not np.isfinite(cx + cy + dx + dy + bg).all():
        return None
    if np.ptp(q) > 0:
        return None
    v = shape(x, h, 0.035)
    ff = (1 - s / np.median(s)) * 1.0e6
    C = np.column_stack([cx, cy]) * 1.0e3
    D = np.column_stack([dx, dy]) * 1.0e3
    trend = np.column_stack([x * 0 + 1, x, x * x])
    D -= D.mean(axis=0)
    C -= C.mean(axis=0)

    def ls(B, Y):
        z = np.linalg.pinv(np.column_stack([B, v]))[-1]
        return z @ Y

    return np.r_[
        ls(trend, ff),
        ls(trend, C),
        ls(trend, C - D),
        ls(np.column_stack([trend, D]), C),
        ls(np.column_stack([trend, D, bg - bg.mean()]), C),
    ]


def matrix(h):
    return (
        np.diag([h["CDELT1"], h["CDELT2"]])
        @ np.array([[h[f"PC{i}_{j}"] for j in [1, 2]] for i in [1, 2]])
        * 3600.0
    )


def main():
    g, tt = load_catalog()
    out = []
    ref = []
    positive = []
    for k, e, h, f in [
        (6521045, 389.3235, 14.712228 / 24, "kplr006521045-2010078095331_llc.fits"),
        (8874090, 171.45656, 16.77194 / 24, "kplr008874090-2009259160929_llc.fits"),
    ]:
        with fits.open(search(f)) as a:
            Q = int(a[0].header["QUARTER"])
            W = matrix(a[2].header)
        X = load(k, True)
        m = distance(X[0], g[k], tt) > 1
        for span in [1.8, 2.4]:
            z = fit_event(X, m, e, h, span)
            for label, sel in [("quarter", X[3] == Q), ("season", (X[3] - Q) % 4 == 0)]:
                # Overlapping control placements. Exclude the vicinity of the event.
                controls = []
                for t in np.arange(130.0, 1592.0, 0.33 * h):
                    j = np.searchsorted(X[0], t)
                    if j == len(sel) or not sel[j] or abs(e - t) < (span + 1) * h:
                        continue
                    u = fit_event(X, m, t, h, span)
                    if u is not None:
                        controls.append(u)
                D = np.array(controls)
                for index, model in enumerate(
                    ["raw", "corrected", "pointing", "background"]
                ):
                    s = slice(1 + 2 * index, 3 + 2 * index)
                    shift = z[s]
                    proxy = -(W @ shift) * 1.0e3 / z[0]
                    center = D[:, s] - np.median(D[:, s], axis=0)
                    # Robust scale before calculating 2-D distance.
                    scale = medstd(center[:, 0]), medstd(center[:, 1])
                    V = np.linalg.inv(
                        np.cov(
                            np.clip(
                                center, -4 * np.asarray(scale), 4 * np.asarray(scale)
                            ).T
                        )
                    )
                    r2 = np.sum((center @ V) * center, axis=1)
                    x = shift - np.median(D[:, s], axis=0)
                    test = x @ V @ x
                    out.append(
                        [
                            k,
                            span,
                            label,
                            model,
                            z[0],
                            *shift,
                            *scale,
                            len(r2),
                            int((r2 >= test).sum()),
                            np.mean(r2 >= test),
                            *proxy,
                        ]
                    )
                if span == 1.8 and label == "quarter":
                    for row in D:
                        ref.append([k, *row])
        for u in g[k].itertuples():
            if u.koi_disposition != "CONFIRMED":
                continue
            m2 = distance(X[0], g[k], tt, u.kepoi_name) > 1
            ep = np.arange(u.koi_time0bk, 1592, u.koi_period)
            for t in ep:
                j = np.searchsorted(X[0], t)
                if j == X.shape[1] or (X[3, j] - Q) % 4 != 0:
                    continue
                r = fit_event(X, m2, t, u.koi_duration / 24)
                if r is not None:
                    positive.append([k, u.kepler_name, t, *r])
    col = "sap cx cy mx my px py bx by".split()
    for name, rows, cols in [
        (
            "centroids",
            out,
            "kic span reference model sap x y scat_x scat_y n ge tail east north".split(),
        ),
        ("offphase", ref, ["kic"] + col),
        ("known", positive, ["kic", "planet", "bk"] + col),
    ]:
        pd.DataFrame(rows, columns=cols).to_csv(
            name + ".csv", index=False, float_format="%.8g"
        )


if __name__ == "__main__":
    main()
