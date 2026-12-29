"""Fixed-width, common-method competition among all analyzed hosts using both signs."""

import ctypes as C
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from audit192 import HERE, K, good, step
from shape192 import TRIALS

D = C.c_double
I = C.c_int
V = np.ctypeslib.ndpointer(dtype="float64", flags="C_CONTIGUOUS")


class Search:
    def __init__(self, root):
        f = C.CDLL(str((root / "likelihood.so").resolve()))
        self.templates = f.templates
        self.templates.argtypes = [I, V, V, V, D, D, I, V, V, V]
        self.templates.restype = None
        self.surface = f.surface
        self.surface.argtypes = [I, V, V, V, D, I, V, V]
        self.surface.restype = None

    def matched(self, X, epochs, h):
        t, y, s = X
        a = np.zeros(len(epochs))
        b = a.copy()
        self.templates(len(t), t, y, s, step, h, len(a), epochs, a, b)
        return a, b

    def at(self, X, p, e, h):
        c = e + np.arange(-4, 56) * p
        a, b = self.matched(X, c, h)
        return [np.count_nonzero(b), a.sum() / b.sum(), a.sum() / np.sqrt(b.sum())]


def prepare(root, k, kois):
    raw = np.load(root / f"{k}.npz")["X"]
    t = raw[0]
    m = good(t, kois) > 1.05
    t, y, _a, q = raw[:, m]
    s = np.empty(len(t))
    for j in np.unique(q):
        ok = q == j
        f = y[ok]
        f = 1.0e6 * (f / np.median(f) - 1.0)
        y[ok] = f
        s[ok] = 1.4826 * np.median(abs(np.diff(f))) / np.sqrt(2.0)
    ok = np.isfinite(s) & (s > 0)
    return tuple(np.ascontiguousarray(x[ok]) for x in (t, y, s))


def measure(search, X, k, h):
    start = time.process_time()
    dx = step * 0.5
    start_epoch = 120.0
    phase = np.arange(start_epoch, 1605.0, dx)
    periods = np.linspace(31, 45, 7001)
    a, b = search.matched(X, phase, h)
    out = np.zeros((len(periods), 7))
    search.surface(len(a), a, b, (b > 0).astype(float), dx, len(periods), periods, out)
    evaluations = int(out[:, 0].sum())
    results = []
    for sign, col in [(1, 1), (-1, 4)]:
        index = np.argmax(sign * out[:, col])
        p = periods[index]
        e = out[index, col + 1] * dx + start_epoch
        z = sign * out[index, col]
        results.append([k, h, sign, evaluations, p, e, z, *search.at(X, p, e, h)])
    print(
        k,
        round(h * 24, 2),
        evaluations,
        round(results[0][6], 2),
        round(results[1][6], 2),
        round(time.process_time() - start, 2),
        flush=True,
    )
    return results


def main(root):
    KOI = pd.read_csv(root / "koi.csv", low_memory=False)
    S = Search(root)
    counts = pd.read_csv(HERE / "counts.csv")
    rows = []
    for k in [K, *counts.kic[counts.kic != K]]:
        X = prepare(root, k, KOI[KOI.kepid == k])
        for width in [12, 10, 5]:
            h = width * step
            dest = root / f"surface_{k}_{width}.csv"
            cols = [
                "kic",
                "duration",
                "sign",
                "trials",
                "days",
                "epoch",
                "score",
                "n",
                "depth",
                "exact",
            ]
            if not dest.exists():
                pd.DataFrame(measure(S, X, k, h), columns=cols).to_csv(
                    dest, index=False
                )
            rows.append(pd.read_csv(dest))
        if k == K:
            print("Fixed templates", flush=True)
            estimates = []
            for w in [12, 10, 5]:
                for name, p, e, h in TRIALS:
                    v = S.at(X, p, e, step * w)
                    estimates.append([name, w, p, e, *v])
                    print(estimates[-1])
            pd.DataFrame(
                estimates,
                columns=[
                    "trial",
                    "width_cadences",
                    "period",
                    "epoch",
                    "n",
                    "depth",
                    "ratio",
                ],
            ).to_csv(HERE / "comparisons192.csv", index=False, float_format="%.9g")
    R = pd.concat(rows)
    R.to_csv(HERE / "maxima.csv", index=False, float_format="%.9g")
    print(R.nlargest(12, "score").to_string(index=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
