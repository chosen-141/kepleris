"""Within-star calibration of fixed trial scores using other phases at the same period."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from acquire import HERE
from audit192 import K, good
from likelihood import Search, prepare


def calibrated(machine, X, p, e, h, sign):
    shifts = np.arange(2048) * p / 2048.0
    other = (shifts > 0.75) & (shifts < p - 0.75)
    times = (e + shifts[None, :] + p * np.arange(-3, 56)[:, None]).ravel()
    a, b = machine.matched(X, times, h)
    u, v = a.reshape(-1, len(shifts)) * sign, b.reshape(-1, len(shifts))
    n = (v > 0).sum(axis=0)
    total = u.sum(axis=0)
    den = v.sum(axis=0)
    z = total / np.sqrt(np.maximum(den, 1.0e-18))
    std = z[other].std()
    med = np.median(z[other])
    robust = 1.4826 * np.median(abs(z[other] - med))
    support = (u[:, 0] > 0).sum()
    # The first event has cycle number -3.
    balance = (
        np.sum(u[::2, 0]) / max(np.sum(v[::2, 0]), 1.0e-10),
        np.sum(u[1::2, 0]) / max(np.sum(v[1::2, 0]), 1.0e-10),
    )
    # Minimum score after deleting one event. Scores are not significance levels.
    leave = (total[0] - u[:, 0]) / np.sqrt(np.maximum(den[0] - v[:, 0], 1.0e-18))
    return [
        n[0],
        support,
        total[0] / den[0],
        z[0],
        std,
        robust,
        (z[0] - med) / std,
        (z[0] - med) / robust,
        np.max(z[other]),
        np.min(z[other]),
        *balance[::-1],
        (leave.min() - med) / std,
    ]


def generate(root):
    Koi = pd.read_csv(root / "koi.csv", low_memory=False)
    counts = pd.read_csv(HERE / "counts.csv")
    ref = (
        pd.read_csv(
            root / "times",
            sep="\t",
            comment="#",
            dtype=str,
            usecols=["KOI", "tn", "O-C"],
        )
        .iloc[2:]
        .astype(float)
    )
    ref["bkjd"] = ref.tn + 67 + ref["O-C"] / 1440
    ref.sort_values("bkjd", inplace=True)
    S = Search(root)
    out = []
    for k in [K, 6685609, *counts.kic[~counts.kic.isin([K, 6685609])]]:
        fn = root / f"revised_{k}.csv"
        if not fn.exists():
            files = list(root.glob(f"surface_{k}_*.csv"))
            if len(files) != 3:
                continue
            candidates = pd.concat([pd.read_csv(f) for f in files])
            depth = []
            X = prepare(root, k, Koi[Koi.kepid == k])
            kk = Koi[Koi.kepid == k]
            ttv = good(X[0], kk, ref[ref.KOI.isin(kk.kepoi_name.str[1:].astype(float))])
            for sign, g in candidates.groupby("sign", sort=False):
                g = g.nlargest(1, "score").iloc[0]
                row = calibrated(S, X, g.days, g.epoch, g.duration, sign)
                alt = []
                for radius in [1.05, 1.65]:
                    t, y, s = X
                    alt.extend(
                        S.at(
                            (t[ttv > radius], y[ttv > radius], s[ttv > radius]),
                            g.days,
                            g.epoch,
                            g.duration,
                        )
                    )
                depth.append([k, sign, g.days, g.epoch, g.duration, *row, *alt])
            cols = [
                "kic",
                "sign",
                "days",
                "epoch",
                "duration",
                "n",
                "positive",
                "depth",
                "nominal",
                "sd",
                "mad",
                "scaled",
                "robust",
                "maximum",
                "minimum",
                "even",
                "odd",
                "omit",
                "ttv_n",
                "ttv_depth",
                "ttv_score",
                "wide_n",
                "wide_depth",
                "wide_score",
            ]
            R = pd.DataFrame(depth, columns=cols)
            R.to_csv(fn, index=False)
        out.append(pd.read_csv(fn))
    D = pd.concat(out, ignore_index=True)
    print(len(D))
    print(D.nlargest(12, "scaled").round(3).to_string(index=False))
    if len(D) == 2 * len(counts):
        D.to_csv(HERE / "rank.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
