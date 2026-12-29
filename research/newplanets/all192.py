"""Re-search all quarters at single-cadence resolution, then compare the two ephemerides."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

from acquire import HERE
from analyze import events, fftsearch, process, refine, stats, step
from audit192 import K, catalog

R = 33.34
E2 = 128.970372


def allpeaks(root, k=K):
    kois = catalog(root)
    rawdata = np.load(root / f"{k}.npz")["X"]
    X = process(rawdata, kois)
    t, _q, y, _a, s = X
    ix = np.rint((t - t.min()) / step).astype(int)
    w = np.bincount(ix)
    v = np.bincount(ix, weights=(y / s - np.mean(y / s)))
    S = fftsearch(v, w, root / "opt.so", 25, 2500)
    print("Full grid", len(S), flush=True)
    rows = []
    for sign, col in [(1, 1), (-1, 4)]:
        prior = []
        b = find_peaks(S[:, col])[0]
        for ix in b[np.argsort(-S[b, col])]:
            p = S[ix, 0] * step
            if any(abs(1 - p / x) < 0.001 for x in prior):
                continue
            prior.append(p)
            e = t.min() + S[ix, col + 1] * step
            h = S[ix, col + 2] * step
            pp, ee, hh, z = refine(X, p, e, h, sign)
            summary = stats(events(X, pp, ee, hh, sign))
            rows.append(
                [sign, len(prior), len(S), p, S[ix, col], pp, ee, hh, z, *summary]
            )
            if len(prior) >= 24:
                break
    F = pd.DataFrame(
        rows,
        columns=[
            "sign",
            "rank",
            "evaluations",
            "original_p",
            "fast",
            "days",
            "epoch",
            "duration",
            "score",
            "n",
            "depth",
            "sem",
            "z",
            "sap",
            "fraction",
            "median",
        ],
    )
    F.to_csv(HERE / "all192.csv", index=False, float_format="%.11g")
    print(F.loc[F["rank"] <= 6].round(4).to_string(index=False))


if __name__ == "__main__":
    allpeaks(Path(sys.argv[1]))
