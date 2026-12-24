"""Independent interval tests of dimmings in previously published variable-star apertures."""

from timing import load, root
from astropy.timeseries import BoxLeastSquares
import numpy as np, pandas as pd
from scipy.ndimage import median_filter
from concurrent.futures import ProcessPoolExecutor


def residual(t, y):
    # Local median per continuous interval. Do not fit transit periods on the test data.
    z = y.copy()
    for i in np.split(np.arange(len(t)), np.where(np.diff(t) > 0.18)[0] + 1):
        if len(i) < 60:
            z[i] = np.nan
            continue
        z[i] -= median_filter(z[i], size=49)
    scale = np.nanmedian(abs(z)) * 1.483
    return np.clip(z / scale, -8, 8), scale


def examine(t, z, p, d, e):
    n = np.floor((t - e) / p + 0.5).astype(int)
    a = abs(t - e - n * p)

    def by(phase):
        inside = abs(a - phase) < d * 0.48
        out = (abs(a - phase) > d * 0.9) & (abs(a - phase) < d * 1.9)
        key = n - n.min() if not phase else np.floor((t - e) / p).astype(int)
        key = key - key.min()
        L = key.max() + 1
        avg = []
        for m in (inside, out):
            count = np.bincount(key[m], minlength=L)
            u = np.bincount(key[m], z[m], minlength=L) / np.maximum(1, count)
            u[count < 2] = np.nan
            avg.append(u)
        diff = avg[1] - avg[0]
        return diff

    delta = by(0)
    good = np.isfinite(delta)
    x = delta[good]
    if len(x) < 3:
        return [len(x)] + [np.nan] * 6
    h = np.arange(len(delta))[good] % 2

    def signal(u):
        return u.mean() / max(u.std(ddof=1), 1e-6) * np.sqrt(len(u))

    alt = np.nanmean(by(p / 2))
    return [
        len(x),
        x.mean(),
        signal(x),
        np.mean(x > 0),
        x[h == 0].mean() if (h == 0).any() else np.nan,
        x[h == 1].mean() if (h == 1).any() else np.nan,
        alt,
    ]


def run(args):
    k, seed = args
    dest = root / f"box_{k}.csv"
    if dest.exists():
        return
    t, y, j = load(k)
    train = t < 495
    masks = [train, ~train]
    series = []
    for mask in masks:
        tt = t[mask]
        z, scale = residual(tt, y[mask])
        ok = np.isfinite(z)
        series.append((tt[ok], z[ok], scale))
    tt, z, s = series[0]
    periods = np.geomspace(2.2, 55, 14400)
    records = []
    for sign in [1, -1]:
        B = BoxLeastSquares(tt, sign * z)
        broad = B.power(periods, [0.082, 0.164, 0.246], oversample=3, objective="snr")
        P = broad.period[np.argmax(broad.power)]
        fine = B.power(
            P * (1 + np.linspace(-0.00031, 0.00031, 51)),
            [0.082, 0.123, 0.164, 0.205, 0.246],
            oversample=6,
            objective="snr",
        )
        a = fine.power.argmax()
        p, d, e = fine.period[a], fine.duration[a], fine.transit_time[a]
        rec = {
            "kic": k,
            "polarity": "dip" if sign == 1 else "peak",
            "p": p,
            "d": d,
            "e": e,
            "bls": fine.power[a],
            "scale": s,
            "published": seed,
        }
        for i, (T, Y, S) in enumerate(series):
            data = examine(T, Y * sign, p, d, e)
            for col, val in zip(
                ["n", "contrast", "score", "positive", "even", "odd", "other"], data
            ):
                rec[["train_", "test_"][i] + col] = val
        records.append(rec)
    pd.DataFrame(records).to_csv(dest, index=False)
    print(k, flush=True)


def combine():
    G = pd.read_csv("iris_spectra.csv")
    R = pd.concat(
        [pd.read_csv(root / f"box_{k}.csv") for k in G.kic], ignore_index=True
    )
    R["repeat"] = (
        (R.train_score > 5)
        & (R.test_score > 5)
        & (R.train_positive > 0.65)
        & (R.test_positive > 0.65)
        & (R.test_n >= 5)
    )
    R.to_csv("residuals.csv", float_format="%.7g", index=False)


if __name__ == "__main__":
    S = pd.read_csv("iris_spectra.csv")
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(run, zip(S.kic, S.period)))
    combine()
