"""Inspect reserved cadences at frozen ephemerides, preserving instrument warnings."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from acquire import HERE
from audit192 import catalog, good, load


def run(root):
    T = pd.read_csv(HERE / "fits192.csv")
    X = load(root)
    X = X[np.isfinite(X.TIME + X.PDCSAP_FLUX + X.SAP_FLUX)].copy()
    kois = catalog(root)
    tt = pd.read_csv(HERE / "observed192.csv")
    d = good(X.TIME.values, kois)
    d2 = good(X.TIME.values, kois, tt)
    q = X.quality.values
    core = (q == 0) & (d > 1.05) & (d2 > 1.05)
    z = 128 | 8192
    v = 131072 | 262144
    labels = {
        "original": core,
        "cosmic": (q > 0) & ((q & ~z) == 0) & (d2 > 1.05),
        "expanded_flags": (q > 0) & ((q & ~(z | v)) == 0) & (d2 > 1.05),
        "mask_edges": (q == 0) & (d2 > 0.70) & (d <= 1.05),
    }
    rows = []
    summ = []
    t = X.TIME.values
    y = X[["PDCSAP_FLUX", "SAP_FLUX"]].to_numpy()
    for r in T[T.fit == "profile"].itertuples():
        p, e, h = r.days, r.epoch, r.hours / 24
        cycles = np.rint((t - e) / p).astype(int)
        dt = t - e - cycles * p
        for n in np.unique(cycles):
            base = (cycles == n) & core & (abs(dt) < 0.6) & (abs(dt) > 0.18)
            if min((base & (dt < 0)).sum(), (base & (dt > 0)).sum()) < 4:
                continue
            A = np.vander(dt[base], 2)
            beta = np.linalg.lstsq(A, y[base], rcond=None)[0]
            err = np.std(y[base] - A @ beta, axis=0, ddof=2)
            for label, ok in labels.items():
                m = ok & (cycles == n) & (abs(dt) < h / 2)
                if not m.any():
                    continue
                B = np.vander(dt[m], 2)
                w = B.mean(axis=0)
                f = 1 / m.sum() + w @ np.linalg.pinv(A.T @ A) @ w
                depth = (B @ beta - y[m]).mean(axis=0)
                rows.append(
                    [
                        r.signal,
                        label,
                        n,
                        m.sum(),
                        int(np.bitwise_or.reduce(q[m])),
                        *depth,
                        *(err * f**0.5),
                    ]
                )
    A = pd.DataFrame(
        rows,
        columns=[
            "trial",
            "category",
            "cycle",
            "n",
            "flags",
            "pdc",
            "sap",
            "se",
            "sap_se",
        ],
    )
    A.to_csv(HERE / "extraevents192.csv", index=False, float_format="%.8g")
    for u in ("A", "B", "C"):
        for v in labels:
            g = A[(A.trial == u) & (A.category == v)]
            if not len(g):
                summ.append([u, v, 0, 0, *([np.nan] * 6)])
                continue
            summ.append(
                [
                    u,
                    v,
                    len(g),
                    g.n.sum(),
                    g.pdc.mean(),
                    g.pdc.sem(),
                    g.sap.mean(),
                    g.sap.sem(),
                    (g.pdc > 0).sum(),
                    np.linalg.norm(g.se.values) / len(g),
                ]
            )
    R = pd.DataFrame(
        summ,
        columns=[
            "trial",
            "category",
            "events",
            "samples",
            "pdc",
            "sem",
            "sap",
            "sap_sem",
            "positive",
            "white_se",
        ],
    )
    print(R.round(2).to_string(index=False))
    R.to_csv(HERE / "extra192.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
