"""Exact sign randomizations by Kepler quarter for training-eligible templates."""

import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from analyze import HERE, events, process, split


def run(root):
    P = pd.concat(
        [pd.read_csv(root / f"{k}.peaks") for k in pd.read_csv(HERE / "counts.csv").kic]
    )
    P = P[(P.train_n >= 12) & (P.check_n >= 8) & (P.train_z >= 5) & (P.train_sap > 0)]
    kois = pd.read_csv(root / "koi.csv", low_memory=False)
    signs = np.array(list(itertools.product([1.0, -1.0], repeat=5)))
    rows = []
    zsets = []
    for k, g in P.groupby("kic"):
        X = np.load(root / f"{k}.npz")["X"]
        check = split(process(X, kois[kois.kepid == k]))[1]
        for r in g.itertuples():
            n, d, a, q, _, _ = events(check, r.period, r.epoch, r.days, r.sign)
            pattern = signs[:, np.rint(q / 3).astype(int) - 1]
            x = pattern * d[None, :]
            sap = pattern @ a / len(a)
            z = x.mean(axis=1) / x.std(ddof=1, axis=1) * np.sqrt(len(n))
            assert abs(z[0] - r.check_z) < 1e-6 and abs(sap[0] - r.check_sap) < 1e-6
            used = np.unique(q)
            upper = (z >= z[0] - 1.0e-9).sum()
            zsets.append(np.where(sap > 0, z, -np.inf))
            rows.append(
                [
                    k,
                    r.sign,
                    r.rank,
                    r.period,
                    len(n),
                    len(used),
                    z[0],
                    sap[0],
                    upper,
                    upper / 32.0,
                    ((z >= 3) & (sap > 0)).sum(),
                    *[(d[q == j].sum()) for j in [3, 6, 9, 12, 15]],
                ]
            )
    out = pd.DataFrame(
        rows,
        columns=[
            "kic",
            "sign",
            "rank",
            "days",
            "n",
            "quarters",
            "observed",
            "sap",
            "ge",
            "fraction",
            "pass_count",
            "sum3",
            "sum6",
            "sum9",
            "sum12",
            "sum15",
        ],
    )
    out.to_csv(HERE / "holdout.csv", index=False, float_format="%.9g")
    Z = np.stack(zsets)
    results = []
    for sign in [1, -1]:
        D = out[out.sign == sign]
        for threshold in [3.0, 3.1250654]:
            # Only one count per host. Independent sign draws across stars versus common quarter signs.
            hosts = (
                np.stack([np.max(Z[g.index], axis=0) for _, g in D.groupby("kic")])
                >= threshold
            )
            results.append(
                [
                    sign,
                    threshold,
                    len(D),
                    len(hosts),
                    hosts[:, 0].sum(),
                    hosts.mean(axis=1).sum(),
                    1 - np.prod(1 - hosts.mean(axis=1)),
                    hosts.any(axis=0).mean(),
                ]
            )
    F = pd.DataFrame(
        results,
        columns=[
            "sign",
            "threshold",
            "templates",
            "hosts",
            "observed",
            "mean",
            "independent",
            "common",
        ],
    )
    print(F)
    print(out[out.kic == 9146018].to_string(index=False))
    F.to_csv(HERE / "family.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
