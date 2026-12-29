"""Fixed-ephemeris tests of residual dimmings and brightenings in 133 additional hosts."""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.signal import find_peaks

from acquire import HERE

sys.path.insert(0, str(HERE.parent / "full"))
from search import fftsearch, step

sys.path.pop(0)


def raw(files):
    qlist = []
    for f in files:
        with fits.open(f, memmap=False) as h:
            b = h[1].data
            t, y, a = (b[n].astype(float) for n in ("TIME", "PDCSAP_FLUX", "SAP_FLUX"))
            good = (b["SAP_QUALITY"] == 0) & np.isfinite(t + y + a)
            q = int(h[0].header["QUARTER"])
            qlist.append(np.stack([t[good], y[good], a[good], np.full(good.sum(), q)]))
    return np.hstack(qlist)


def process(X, kois, window=1.5, extra=1.05):
    t = X[0]
    use = np.ones(len(t), bool)
    for r in kois.itertuples():
        P, E, H = r.koi_period, r.koi_time0bk, r.koi_duration
        if np.isfinite(P + E + H):
            use &= abs((t - E + P / 2) % P - P / 2) > max(0.055, extra * H / 24)
    result = []
    for q in np.unique(X[3]):
        t, y, a, cc = X[:, (X[3] == q) & use]
        if len(t) < 100:
            continue
        z = [t, cc]
        for v in (y, a):
            f = 1.0e6 * (v / np.median(v) - 1.0)
            base = (
                pd.Series(f, index=pd.to_timedelta(t, unit="D"))
                .rolling(pd.Timedelta(days=window), center=True, min_periods=15)
                .median()
                .values
            )
            r = f - base
            s = 1.4826 * np.nanmedian(abs(r))
            z.append(r.clip(-6 * s, 6 * s))
            if len(z) == 3:
                sigma = s
        z.append(np.full(len(t), sigma))
        z = np.stack(z)
        result.append(z[:, np.isfinite(z.sum(0))])
    return np.hstack(result)


def split(X):
    check = (X[1] > 0) & (X[1] % 3 == 0)
    return X[:, ~check], X[:, check]


def search(X, lib, number=6):
    t, _cc, y, _a, s = X
    dt = step * 2
    ix = np.rint((t - t.min()) / dt).astype(int)
    v = np.bincount(ix, weights=(y / s - np.mean(y / s)))
    w = np.bincount(ix)
    scores = fftsearch(v, w, lib, 18, 1000)
    for j, sign in [(1, 1), (4, -1)]:
        pk = find_peaks(scores[:, j])[0]
        prior = []
        for r in pk[np.argsort(-scores[pk, j])]:
            period = scores[r, 0] * dt
            if any(abs(1 - period / p) < 0.002 for p in prior):
                continue
            prior.append(period)
            yield (
                sign,
                len(prior),
                len(scores),
                period,
                t.min() + scores[r, j + 1] * dt,
                scores[r, j + 2] * dt,
                scores[r, j],
            )
            if len(prior) == number:
                break


def refine(X, period, epoch, length, sign):
    t, _cc, y, _a, s = X
    scale = np.median(s)
    wt = (scale / s) ** 2
    z = -sign * y / scale
    z -= np.average(z, weights=wt)
    # Use one eighth of a native cadence per phase bin. Only accumulate near initial center.
    u = step / 8
    n = np.rint((t - epoch) / period).astype(int)
    lever = n - n.mean()
    dt = t - epoch - n * period
    radius = min(period * 0.36, max(0.32, 1.4 * length))
    m = abs(dt) < radius + 0.16
    dt, z, wt, lever = (f[m] for f in (dt, z, wt, lever))
    dy = z * wt
    b = int(radius / u)
    best = -np.inf
    widths = np.array([2, 3, 4, 5, 6, 8, 10, 12, 14]) * 8
    widths = widths[widths * u < period / 5]
    # candidate center relative to the center of the mission
    centers = np.arange(-min(0.13, 0.14 * period), min(0.13, 0.14 * period), u)
    idx = np.rint(centers / u).astype(int)
    left = idx[None, :] + b - widths[:, None] // 2
    right = left + widths[:, None]
    for shift in np.linspace(-0.15, 0.15, 31) / np.ptp(n):
        j = np.floor((dt - lever * shift) / u).astype(int) + b
        j = j.clip(0, 2 * b - 1)
        num = np.r_[0, np.bincount(j, weights=dy, minlength=2 * b)].cumsum()
        den = np.r_[0, np.bincount(j, weights=wt, minlength=2 * b)].cumsum()
        counts = den[right] - den[left]
        val = (num[right] - num[left]) / np.sqrt(np.maximum(counts, 1))
        row, col = np.unravel_index(np.argmax(val), val.shape)
        if val[row, col] > best:
            best = val[row, col]
            par = (
                period + shift,
                epoch + idx[col] * u - n.mean() * shift,
                widths[row] * u,
                best,
            )
    return par


def events(X, P, E, H, sign=1):
    t, q, y, a, s = X
    n = np.rint((t - E) / P).astype(int)
    dt = t - E - n * P
    r = np.abs(dt) / H
    m = r < 1.75
    n, dt, r, y, a, q, s = (v[m] for v in (n, dt, r, y, a, q, s))
    low = n.min()
    n -= low

    def mean(mask):
        k = np.bincount(n, weights=mask.astype(float))
        return (
            k,
            *[
                np.bincount(n, weights=v * mask) / np.maximum(k, 1)
                for v in (dt, y, a, q, s)
            ],
        )

    L = mean((r > 0.75) & (dt < 0))
    R = mean((r > 0.75) & (dt > 0))
    I = mean(r < 0.5)
    valid = (L[0] >= 2) & (R[0] >= 2) & (I[0] >= max(2, 0.45 * H / step))
    ratio = (I[1] - L[1]) / np.maximum(R[1] - L[1], 1e-10)
    depth = [sign * ((1 - ratio) * L[j] + ratio * R[j] - I[j]) for j in [2, 3]]
    return np.stack([np.arange(len(valid)) + low, *depth, I[4], I[5], I[0]])[:, valid]


def stats(Z):
    n, d, a, _q, _s, _covered = Z
    if len(n) < 3:
        return [len(n)] + [np.nan] * 6
    return [
        len(n),
        d.mean(),
        d.std(ddof=1) / np.sqrt(len(n)),
        d.mean() / d.std(ddof=1) * np.sqrt(len(n)),
        a.mean(),
        np.mean(d > 0),
        np.median(d),
    ]


def paths(root, k):
    return [
        root / a.file
        for a in pd.read_csv(root / f"{k}.receipt").itertuples()
        if a.sha256 != "failed"
    ]


def run(root, k, kois):
    files = paths(root, k)
    if len(files) < 14:
        return
    x = raw(files)
    X = process(x, kois)
    A, B = split(X)
    # Freeze all twelve ephemerides for this host before computing their holdout depths.
    jobs = [(v, refine(A, *v[3:6], v[0])) for v in search(A, root / "opt.so")]
    rows = []
    for v, (p, e, h, refined) in jobs:
        train, check = [stats(events(f, p, e, h, v[0])) for f in (A, B)]
        rows.append(
            [
                k,
                len(files),
                x.shape[1],
                A.shape[1],
                B.shape[1],
                *v,
                p,
                e,
                h,
                refined,
                *train,
                *check,
            ]
        )
    fields = [
        "kic",
        "files",
        "clean",
        "train",
        "check",
        "sign",
        "rank",
        "trials",
        "start_period",
        "start_epoch",
        "start_length",
        "fast",
        "period",
        "epoch",
        "days",
        "native",
    ]
    fields += [
        f"{label}_{col}"
        for label in ["train", "check"]
        for col in ["n", "depth", "se", "z", "sap", "fraction", "median"]
    ]
    D = pd.DataFrame(rows, columns=fields)
    D["repeat"] = (
        (D.train_n >= 12)
        & (D.check_n >= 8)
        & (D.train_z >= 5)
        & (D.check_z >= 3)
        & (D.train_sap > 0)
        & (D.check_sap > 0)
    )
    D.to_csv(root / f"{k}.peaks", index=False)
    np.savez(root / f"{k}.npz", X=x)
    return D


def pipeline(root, watch=False):
    K = pd.read_csv(root / "koi.csv", low_memory=False)
    C = pd.read_csv(HERE / "cohort.csv")
    for k in C.kepid:
        if (root / f"{k}.peaks").exists() and (root / f"{k}.npz").exists():
            continue
        while not (root / f"{k}.receipt").exists() and watch:
            time.sleep(1)
        if not (root / f"{k}.receipt").exists():
            continue
        start = time.time()
        D = run(root, k, K[K.kepid == k])
        if D is not None:
            print(
                k,
                round(time.time() - start, 2),
                D.repeat.sum(),
                D.train_z.max(),
                D.check_z.max(),
                flush=True,
            )
    D = pd.concat(
        [pd.read_csv(p) for p in sorted(root.glob("*.peaks"))], ignore_index=True
    )
    selected = [
        "kic",
        "sign",
        "rank",
        "period",
        "epoch",
        "days",
        "train_z",
        "check_z",
        "train_sap",
        "check_sap",
        "repeat",
    ]
    for sign, name in [(1, "dips"), (-1, "peaks")]:
        D.loc[D.sign == sign, selected].to_csv(
            HERE / f"{name}.csv", index=False, float_format="%.9g"
        )
    D.drop_duplicates("kic")[
        ["kic", "files", "clean", "train", "check", "trials"]
    ].to_csv(HERE / "counts.csv", index=False)
    D[D.repeat].to_csv(HERE / "repeat.csv", index=False, float_format="%.11g")


if __name__ == "__main__":
    pipeline(Path(sys.argv[1]), "--watch" in sys.argv)
