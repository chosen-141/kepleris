"""Project sinusoidal templates against a smooth decay in positive pulse windows."""

from series import read, flags, ROOT
import numpy as np
from pathlib import Path
import argparse
import pandas as pd


def grid(fast):
    return (2, 60, 1, 15, 1 / 3) if fast else (6, 120, 6, 30, 2)


def interval(h, fast, offset=0):
    start, span, pmin, pmax, step = grid(fast)
    return (h[:, 0] >= start + offset - step * 0.45) & (
        h[:, 0] <= start + offset + span + step * 0.45
    )


def forms(t, fast=False, alt=False):
    x = t - t[0]
    start, span, pmin, pmax, step = grid(fast)
    times = [0.8, 3.6, 16] if fast else [3.0, 12.0, 48.0]
    if alt:
        times = [0.45, 1.6, 6.0, 24.0] if fast else [1.5, 5.0, 18.0, 60.0]
    return np.column_stack([np.ones(len(t)), x / span, np.exp(-x[:, None] / times)])


def pre(X, rho, lag):
    # Gaussian Markov innovations with unit marginal variance.
    c = rho**lag
    c = c.reshape((-1,) + (1,) * (X.ndim - 1))
    return np.concatenate([X[:1], (X[1:] - c * X[:-1]) / np.sqrt(1 - c**2)], axis=0)


def project(Y, Q):
    return Y - Q @ (Q.T @ Y)


def scan(t, y, fast=False, alt=False, rho=None):
    start, span, pmin, pmax, step = grid(fast)
    lag = np.maximum(1, np.rint(np.diff(t) / step).astype(int))
    H = forms(t, fast, alt)
    freq = np.arange(1 / pmax, 1 / pmin + 1e-8, 1 / (span * 6))
    z = 2 * np.pi * (t[:, None] - t[0]) * freq
    B = np.column_stack([np.sin(z), np.cos(z)])
    if rho is None:
        res = project(y, np.linalg.qr(H)[0])
        paired = lag == 1
        rho = np.clip(np.corrcoef(res[:-1][paired], res[1:][paired])[0, 1], 0, 0.995)
    Q = np.linalg.qr(pre(H, rho, lag))[0]
    y0 = project(pre(y, rho, lag), Q)
    V, W = np.hsplit(project(pre(B, rho, lag), Q), 2)
    V /= np.sqrt(np.sum(V * V, axis=0))
    W -= V * np.sum(V * W, axis=0)
    W /= np.sqrt(np.sum(W * W, axis=0))
    power = ((y0 @ V) ** 2 + (y0 @ W) ** 2) / (y0 @ y0)
    ix = power.argmax()
    D = np.column_stack([H, np.sin(z[:, ix]), np.cos(z[:, ix])])
    fit = np.linalg.lstsq(pre(D, rho, lag), pre(y, rho, lag), rcond=None)[0]
    # Fixed-rho Gaussian partial-F tail at one frequency. Diagnostic only.
    local = -(len(y) - len(fit)) / 2 * np.log10(1 - power[ix])
    return dict(
        n=len(y),
        rho=rho,
        period=1 / freq[ix],
        amp=np.hypot(*fit[-2:]),
        power=power[ix],
        score=local,
    ), (fit, D, freq, power, V, W, Q)


def examine(H, fast):
    out = []
    for offset in (0.0, -240.0, 190.0):
        m = interval(H, fast, offset)
        t = H[m, 0]
        b, L, _, _, dt = grid(fast)
        if len(t) < 0.82 * L / dt or np.ptp(t) < 0.9 * L:
            continue
        norm = np.median(H[(H[:, 0] < -14) & (H[:, 0] > -80), 1], axis=0)
        z = H[m, 1] / norm - 1
        a, _ = scan(t, z, fast)
        a["offset"] = offset
        if not offset:
            for nm, x, k in [
                ("sap", H[m, 2] / np.median(H[:, 2]) - 1, False),
                ("alt", z, True),
            ]:
                r = scan(t, x, fast, k)[0]
                a[nm + "_period"] = r["period"]
                a[nm + "_score"] = r["score"]
        out.append(a)
    return out


def process(cache, fast):
    A = pd.read_csv(cache / "all.csv")
    f = flags()
    results = []
    fitfiles = 0
    points = 0
    for fn, g in f.groupby("filename"):
        if fast:
            p = cache / fn.replace("s_lc.fits", "a_fast-lc.fits")
            if not p.exists():
                continue
            a = read(p)
            a = a[(a[:, 9] == 0) & np.isfinite(a[:, :3]).all(1)]
            fitfiles += 1
            points += len(a)
        for r in g.itertuples():
            i = r.Index
            if fast:
                u = (a[:, 0] - r.btjd) * 1440
                x = np.flatnonzero(abs(u) < 3.95)
                if len(x) < 10:
                    continue
                peak = x[a[x, 1].argmax()]
                t0 = a[peak, 0]
                k = abs(u) < 365
                H = a[k].copy()
                H[:, 0] = (H[:, 0] - t0) * 1440
                np.save(cache / f"f{i}.npy", H)
                if np.sum((H[:, 0] < -14) & (H[:, 0] > -80)) < 100:
                    continue
            else:
                if not A.loc[i, "used"]:
                    continue
                t0 = A.loc[i, "time"]
                H = np.load(cache / f"{i}.npy")
            base = np.median(H[(H[:, 0] < -14) & (H[:, 0] > -80), 1])
            peak = H[np.argmin(abs(H[:, 0])), 1] / base - 1
            for q in examine(H, fast):
                q.update(event=i, tic=r.tic, sector=r.sector, time=t0, rise=peak)
                results.append(q)
    R = pd.DataFrame(results)
    print("New inputs", fitfiles, points)
    T = R.query("offset==0").sort_values("score", ascending=False)
    print("count", len(T), T.tic.nunique())
    print(T.head(12).round(4).to_string(index=False))
    print(R.groupby("offset").score.agg(["mean", "median", "max", "size"]))
    name = "fast" if fast else "slow"
    R.to_csv(cache / (name + "_all.csv"), index=False, float_format="%.10g")
    T.to_csv(ROOT / (name + "_scan.csv"), index=False, float_format="%.9g")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("cache", type=Path)
    p.add_argument("--fast", action="store_true")
    a = p.parse_args()
    process(a.cache, a.fast)
