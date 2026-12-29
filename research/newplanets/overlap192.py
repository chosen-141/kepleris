"""Measure how much short-cadence information was excluded from initial light curves."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from audit192 import HERE, catalog, good, step
from cadence192 import read


def run(root):
    short = read(root).query("mission=='Kepler_SC'")
    koi = catalog(root)
    trials = {
        r.signal: (r.days, r.epoch, r.hours / 24)
        for r in pd.read_csv(HERE / "fits192.csv").query("fit=='profile'").itertuples()
    }
    for r in koi.itertuples():
        trials[r.kepoi_name] = (r.koi_period, r.koi_time0bk, r.koi_duration / 24)
    windows = pd.read_csv(HERE / "audit_cadence192.csv").query(
        "group=='Kepler_SC' and usable"
    )
    long = pd.read_pickle(root / "x192.pkl")
    results = []
    weighted = []
    for target, V in windows.groupby("target"):
        other = koi[koi.kepoi_name != target]
        p, e, h = trials[target]
        S = short[good(short.t.to_numpy(), other) > 1.05]
        L = long[good(long.TIME.to_numpy(), other) > 1.05]
        times = L.TIME.to_numpy()
        for event in V.itertuples():
            c = e + event.n * p
            small = S[abs(S.t - c) < 1.75 * h]
            s = small.t.to_numpy()
            x = s - c
            y = small.y.to_numpy()
            b = abs(x) > 0.75 * h
            core = abs(x) < 0.5 * h
            A = np.vander(x, 2)
            beta = np.linalg.lstsq(A[b], y[b], rcond=None)[0]
            u = A @ beta - y
            assert abs(event.pdc - u[core].mean()) < 0.001
            j = np.searchsorted(times, s)
            nearest = np.minimum(abs(times[j] - s), abs(times[j - 1] - s))
            disconnected = (nearest > 0.52 * step) & core
            standalone = noise = np.nan
            if disconnected.any():
                standalone = u[disconnected].mean()
                w = A[disconnected].mean(0)
                noise = np.std(u[b], ddof=2) * np.sqrt(
                    1 / disconnected.sum() + w @ np.linalg.pinv(A[b].T @ A[b]) @ w
                )
            # Use separate fits to core subsamples, fixing their ingress at 4 percent.
            # Components within a window share a baseline, so never sum their evidence.
            for part, m in [
                ("omitted", disconnected),
                ("shared", core & ~disconnected),
                ("all", core),
            ]:
                if m.sum() < 2:
                    continue
                v = np.clip((0.5 * h - abs(x[m])) / (0.04 * h), 0.0, 1.0)
                if v @ v < 0.01:
                    continue
                a = v / (v @ v)
                w = a @ A[m]
                depth = a @ u[m]
                sigma = np.std(u[b], ddof=2) * np.sqrt(
                    a @ a + w @ np.linalg.pinv(A[b].T @ A[b]) @ w
                )
                weighted.append([target, part, event.n, m.sum(), depth, sigma])
            large = L[abs(L.TIME - c) < 1.75 * h]
            z = large.TIME.to_numpy() - c
            g = large.PDCSAP_FLUX.to_numpy()
            ap = abs(z) > 0.75 * h
            pin = abs(z) < 0.5 * h
            lc = np.nan
            if min((ap & (z < 0)).sum(), (ap & (z > 0)).sum()) >= 2 and pin.sum() >= 2:
                D = np.vander(z, 2)
                lc = (
                    D[pin] @ np.linalg.lstsq(D[ap], g[ap], rcond=None)[0] - g[pin]
                ).mean()
            results.append(
                [
                    target,
                    event.n,
                    event.pdc,
                    lc,
                    core.sum(),
                    disconnected.sum(),
                    standalone,
                    noise,
                ]
            )
    R = pd.DataFrame(
        results,
        columns=[
            "target",
            "cycle",
            "sc",
            "lc",
            "samples",
            "separate",
            "depth",
            "white",
        ],
    )
    R.to_csv(HERE / "overlap192.csv", index=False, float_format="%.9g")
    T = pd.DataFrame(
        weighted, columns=["target", "part", "cycle", "n", "depth", "sigma"]
    )
    summary = []
    for (target, part), g in T.groupby(["target", "part"]):
        mu = np.average(g.depth, weights=1 / g.sigma**2)
        se = np.sum(1 / g.sigma**2) ** -0.5
        summary.append([target, part, len(g), g.n.sum(), mu, se])
    W = pd.DataFrame(
        summary, columns=["target", "part", "events", "n", "depth", "white"]
    )
    W.to_csv(HERE / "short192.csv", index=False, float_format="%.9g")
    print(W.to_string(index=False))
    print(R.groupby("target")[["samples", "separate"]].sum())
    print(R.groupby("target")[["sc", "lc", "depth", "white"]].mean())


if __name__ == "__main__":
    run(Path(sys.argv[1]))
