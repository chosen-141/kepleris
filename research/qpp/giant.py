"""Out-of-event ephemeris and pulse diagnostics for TIC 206556679."""

from series import read, ROOT, mad
from blend import coordinates, prediction, TIC
from short import windows
from astropy.timeseries import LombScargle
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
from scipy.optimize import minimize_scalar

T0 = 4183.990554450955
EPOCH = T0 + 140 / 1440


def table(rows, columns, name):
    x = pd.DataFrame(rows, columns=columns.split())
    x.to_csv(ROOT / (name + ".csv"), index=False, float_format="%.12g")
    return x


def bins(t, y, width=5, nmin=1):
    labels = np.rint(t / width).astype(int)
    i = np.flatnonzero(np.diff(labels)) + 1
    return np.array(
        [
            [np.mean(t[k]), *np.median(y[k], axis=0), len(k)]
            for k in np.split(np.arange(len(t)), i)
            if len(k) >= nmin
        ]
    )


def path_for(base, cache, fast, s):
    path = next(base.glob(f"*s{s:04d}*{TIC}*s_lc.fits"))
    if fast:
        path = cache / path.name.replace("s_lc.fits", "a_fast-lc.fits")
    return path


def select(H):
    return H[(H[:, 9] == 0) & np.isfinite(H[:, :3]).all(1)]


def phases(t, period):
    return ((t - 140) / period + 0.5) % 1 - 0.5


def outside(t):
    return (t < -200) | (t > 2000)


def harmonics(t, f, order=3):
    return np.column_stack(
        [np.ones(len(t))]
        + [
            h(t * 2 * np.pi * j * f)
            for j in range(1, order + 1)
            for h in (np.sin, np.cos)
        ]
    )


def shape(t, y, period):
    X = harmonics(t - 140, 1 / period)
    valid = outside(t) & np.isfinite(y) & (abs(y) < 0.05)
    for _ in range(3):
        p = np.linalg.lstsq(X[valid], y[valid], rcond=None)[0]
        dz = y - X @ p
        valid &= abs(dz) < 4 * mad(dz[valid])
    return X @ p


def obtain(base, cache):
    files = {}
    for fast in [True, False]:
        for s in [104, 105]:
            path = path_for(base, cache, fast, s)
            H = select(read(path))
            files[fast, s] = H
            np.save(cache / f"giant{int(fast)}_{s}.npy", H)
    return files


def ephemeris(files, cache):
    rows = []
    points = []
    for fast in (True, False):
        for col in [1, 2]:
            data = []
            for s in [104, 105]:
                H = files[fast, s]
                u = 1440 * (H[:, 0] - T0)
                y = H[:, col] / np.median(H[:, col]) - 1
                m = outside(u) & (abs(y) < 0.05)
                b = bins(u[m], y[m, None], 10, 12 if fast else 3)
                # Approximate 16-hour running median, with a new baseline in each sector.
                z = b[:, 1] - windows(b[:, 1], 97)
                keep = abs(z) < 5 * mad(z)
                data.append(np.column_stack((b[keep, 0], z[keep])))
            for j, g in enumerate([*data, np.vstack(data)]):
                t, y = g.T
                t = (t - 140) / 1440
                ls = LombScargle(t, y)
                f, p = ls.autopower(
                    minimum_frequency=0.4, maximum_frequency=12.0, samples_per_peak=15
                )
                best = f[p.argmax()]

                def fit(k):
                    a = t[k]
                    v = y[k]

                    def loss(x):
                        X = harmonics(a, x)
                        z = v - X @ np.linalg.lstsq(X, v, rcond=None)[0]
                        return z @ z

                    return minimize_scalar(
                        loss,
                        bounds=(best - 0.01, best + 0.01),
                        method="bounded",
                        options={"xatol": 1e-10},
                    ).x

                freq = fit(np.ones(len(t), bool))
                labels = np.floor(t / 2)
                estimates = np.array([fit(labels != k) for k in np.unique(labels)])
                se = estimates.std() * np.sqrt(len(estimates) - 1)
                rows.append(
                    [
                        20 if fast else 120,
                        ["pdc", "sap"][col - 1],
                        ["104", "105", "both"][j],
                        len(t),
                        best,
                        p.max(),
                        freq,
                        se,
                        1440 / freq,
                        1440 * se / freq**2,
                    ]
                )
                if fast and col == 1 and j == 2:
                    P = 1440 / freq
                    for x, w in zip(f, p):
                        points.append([x, w])
                    np.save(cache / "periodogram.npy", points)
    D = table(
        rows,
        "cadence_s reduction sector n ls_peak_cpd power fit_cpd jack_cpd period_min jack_min",
        "rotation",
    )
    print(D.round(5).to_string(index=False))
    return P


def moment(H, path, P):
    t = (H[:, 0] - T0) * 1440
    cells, xy, origin, W = coordinates(path)
    rows = []
    for a, b, tag in [
        (-2, 5, "first"),
        (60, 180, "A"),
        (450, 590, "B"),
        (820, 960, "C"),
    ]:
        for version in ["pre", "both", "phase"]:
            for flag in [0, 1]:
                good = np.isfinite(H[:, :8]).all(1)
                use = good & (t >= a) & (t < b)
                ref = (t < -15) & (t > -360)
                if version == "both":
                    ref |= (t > 1100) & (t < 1200)
                if version == "phase":
                    ref = (t > -3500) & (t < 3600) & outside(t)
                    ref &= abs(H[:, 2] / np.median(H[:, 2]) - 1) < 0.05
                ref &= good
                m = np.median(H[ref, 4:6], axis=0)
                r = H[:, 2] / np.median(H[ref, 2])
                Y = np.column_stack((r - 1, (H[:, 4:6] - m) * r[:, None]))
                X = harmonics(t - 140, 1 / P, 2 if version == "phase" else 0)
                if flag:
                    X = np.column_stack((X, H[:, 6:8]))
                diff = Y[use] - X[use] @ np.linalg.lstsq(X[ref], Y[ref], rcond=None)[0]
                z = diff.mean(0)
                centroid = m + z[1:] / z[0]
                dist = np.linalg.norm(centroid - xy, axis=1)
                pred = np.array(
                    [prediction(cells, xy, w) for w in [0.5, 0.65, 0.8, 0.95, 1.1]]
                )
                gap = np.linalg.norm(centroid - pred, axis=2)
                rows.append(
                    [
                        tag,
                        version,
                        flag,
                        len(diff),
                        z[0],
                        *centroid,
                        *dist,
                        gap[:, 0].max(),
                        gap[:, 1].min(),
                    ]
                )
    return rows


def assess(files, P, base, cache):
    rows = []
    neighbors = []
    phasecurves = []
    for fast in [True, False]:
        H = files[fast, 104]
        t = (H[:, 0] - T0) * 1440
        cadence = 20 if fast else 120
        path = path_for(base, cache, fast, 104)
        neighbors.extend([[cadence, *r] for r in moment(H, path, P)])
        for k in [1, 2]:
            y = H[:, k] / np.median(H[:, k]) - 1
            y0 = shape(t, y, P)
            label = "pdc" if k == 1 else "sap"
            for name, ref in [
                ("local", np.full(len(t), np.median(y[(t < -15) & (t > -120)]))),
                ("sector", np.zeros(len(t))),
                ("harmonic", y0),
            ]:
                z = (y - ref) / (1 + ref)
                for a, b, tag in [
                    (-6, 8, "first"),
                    (15, 330, "A"),
                    (340, 705, "B"),
                    (710, 1080, "C"),
                    (-6, 1080, "all"),
                ]:
                    use = (t >= a) & (t < b)
                    X = t[use]
                    Y = z[use]
                    j = np.argmax(Y)
                    ed = np.trapezoid(Y, X) * 60
                    Y > 0.5 * Y[j]
                    mid = (X * Y.clip(0)).sum() / Y.clip(0).sum()
                    rows.append(
                        [
                            cadence,
                            label,
                            name,
                            tag,
                            len(X),
                            np.diff(X).max() * 60,
                            X[j],
                            T0 + X[j] / 1440,
                            Y[j],
                            mid,
                            ed,
                        ]
                    )
            x = (t > -440) & (t < 1370)
            phasecurves.append(bins(t[x], np.column_stack([y[x], y0[x]]), 5, 1))
            res = (y - y0) / (1 + y0)
            np.save(
                cache / f"corrected{cadence}_{label}.npy",
                np.column_stack((t, y, y0, res)),
            )
    R = table(
        rows,
        "cadence_s reduction baseline stage n gap_s peak_min peak_btjd height mean_min ed_s",
        "crests",
    )
    print(R.query('cadence_s==20 and reduction=="pdc"').round(5).to_string(index=False))
    S = table(
        neighbors,
        "cadence_s stage baseline pointing n excess x y target_px neighbor_px target_model_max neighbor_model_min",
        "origin",
    )
    print(S.query('pointing==1 and baseline=="phase"').round(4).to_string(index=False))
    combined = []
    for idx, (dt, reduction) in enumerate(
        [(20, "pdc"), (20, "sap"), (120, "pdc"), (120, "sap")]
    ):
        a = phasecurves[idx]
        data = pd.DataFrame(a, columns=["dt", "flux", "trend", "n"])
        data["bin"] = np.rint(data.dt / 5).astype(int)
        data = data.set_index("bin").add_prefix(f"{reduction}{dt}_")
        combined.append(data)
    K = pd.concat(combined, axis=1).sort_index()
    K.to_csv(ROOT / "profile.csv", float_format="%.7g")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("base", type=Path)
    p.add_argument("cache", type=Path)
    args = p.parse_args()
    files = obtain(args.base, args.cache)
    P = ephemeris(files, args.cache)
    assess(files, P, args.base, args.cache)
