"""Test the 37.78-day fold against phase shifts, nearby periods and dilution by selection."""

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from audit192 import HERE, E, H, P, offset, step


class Kernels:
    """Local difference depths on an arbitrary grid of event centers by prefix sums."""

    def __init__(self, X):
        X = X[X.distance_ttv > 1.05]
        self.t = X.TIME.values
        self.y = X.PDCSAP_FLUX.values
        self.c = np.r_[0.0, np.cumsum(self.y)]
        self.x = np.r_[0.0, np.cumsum(self.t)]
        self.hold = np.r_[0, np.cumsum(X.check.values.astype(int))]

    def at(self, z, h=H):
        j = np.searchsorted(
            self.t, z[..., None] + h * np.array([-1.75, -0.75, -0.5, 0.5, 0.75, 1.75])
        )

        def avg(u, v):
            l, r = j[..., u], j[..., v]
            n = r - l
            return (
                n,
                (self.x[r] - self.x[l]) / np.maximum(1, n),
                (self.c[r] - self.c[l]) / np.maximum(1, n),
            )

        l, t, y = avg(0, 1)
        r, v, a = avg(4, 5)
        k, u, b = avg(2, 3)
        ok = (l >= 2) & (r >= 2) & (k >= max(2, 0.45 * h / step))
        ischeck = (self.hold[j[..., 3]] - self.hold[j[..., 2]]) * 2 > k
        val = y + (a - y) * (u - t) / np.maximum(v - t, 1e-12) - b
        return np.where(ok, val, np.nan), ischeck

    def matrix(self, p, e, h=H):
        z = e[..., None] + p[..., None] * np.arange(-3, int(1500 / np.min(p)) + 4)
        return self.at(z, h)


def summarize(B):
    x = np.nan_to_num(B, nan=0.0)
    n = np.isfinite(B).sum(axis=-1)
    y = x.sum(axis=-1)
    se = np.sqrt(
        np.maximum((x * x).sum(-1) - y * y / np.maximum(n, 1), 0)
        / np.maximum(n - 1, 1)
        / np.maximum(n, 1)
    )
    return (
        n,
        y / np.sqrt(np.maximum(1, n)),
        y / np.maximum(1, n),
        se,
        (B > 0).sum(axis=-1),
    )


def main(root):
    X = pd.read_pickle(root / "x192.pkl")
    W = Kernels(X)
    main, hold = W.matrix(np.array(P), np.array(E))
    # Dense common-phase controls. Adjacent grid points are correlated.
    phases = np.arange(0, 1, 1 / 16384)
    phases = phases[np.minimum(phases, 1 - phases) * P > 2 * H]
    A, test = W.matrix(np.full(len(phases), P), E + phases * P)
    rows = []
    for name, select, s in [
        ("all", np.ones_like(hold), np.ones_like(test)),
        ("train", ~hold, ~test),
        ("check", hold, test),
    ]:
        n, t, d, se, support = summarize(np.where(select, main, np.nan))
        nn, z, depth, sigma, pos = summarize(np.where(s, A, np.nan))
        for radius in [0, 1, 3]:
            m = abs(nn - n) <= radius
            record = [
                name,
                radius,
                n,
                t,
                d,
                se,
                support,
                int(m.sum()),
                int(np.sum(z[m] >= t)),
                int(np.sum(z[m] <= -t)),
                int(np.sum(depth[m] / sigma[m] >= d / se)),
                int(np.sum((pos[m] / nn[m]) >= support / n)),
                np.std(z[m]),
                np.std(depth[m]),
                np.max(z[m]),
                np.min(z[m]),
            ]
            rows.append(record)
    D = pd.DataFrame(
        rows,
        columns=[
            "interval",
            "count_radius",
            "n",
            "score",
            "mean",
            "sem",
            "support",
            "shifts",
            "deeper",
            "brighter",
            "larger_t",
            "support_rate",
            "scale",
            "depth_scale",
            "max",
            "min",
        ],
    )
    D.to_csv(HERE / "shift192.csv", index=False, float_format="%.9g")
    print(D.to_string(index=False), flush=True)
    # Fixed arbitrary period aliases. Include all historical-cycle aliases to 1/8.
    rows = []
    for factor in [
        1 / 8,
        1 / 7,
        1 / 6,
        1 / 5,
        1 / 4,
        1 / 3,
        1 / 2,
        2 / 3,
        1.0,
        1.5,
        2.0,
        3.0,
    ]:
        d, m = W.matrix(np.array(P * factor), np.array(E))
        cycles = np.arange(-3, int(1500 / (P * factor)) + 4)
        for label, mask in [
            ("all", np.ones_like(m)),
            ("new", abs(offset(E + cycles * P * factor, P, E)) > 2 * H),
        ]:
            keep = mask & np.isfinite(d)
            if not keep.any():
                continue
            rows.append([factor, label, *summarize(d[keep])])
    B = pd.DataFrame(
        rows, columns=["factor", "windows", "n", "score", "mean", "sem", "support"]
    )
    B.to_csv(HERE / "aliases192.csv", index=False, float_format="%.8g")
    print(B.round(2).to_string(index=False), flush=True)
    # Probe all disjoint folds from 31 through 45 d. Evaluate on a lookup grid.
    dx = step / 8
    z0 = 100.0
    grid = np.arange(z0, 1650, dx)
    a, _check = W.at(grid)
    y = np.nan_to_num(a)
    n = np.isfinite(a).astype(np.int8)
    gridp = np.linspace(31, 45, 2801)
    # Keep a distinct epoch with either sign. Score threshold is exact for the reference.
    ref = summarize(main)
    cputime = time.process_time()
    results = []
    for p in gridp:
        e = np.arange(120, 120 + p, step)
        z = e[:, None] + p * np.arange(-1, 50)
        idx = np.rint((z - z0) / dx).astype(int).clip(0, len(grid) - 1)
        overlap = (abs(offset(z, P, E)) <= 2 * H) & (z >= 120) & (z < 1592)
        count = n[idx].sum(axis=1)
        eligible = (count >= 22) & (~overlap.any(axis=1))
        s = y[idx].sum(axis=1) / np.sqrt(np.maximum(1, count))
        score = s[eligible]
        for direction in [1, -1]:
            sub = np.where(eligible, s * direction, -np.inf)
            best = sub.argmax()
            results.append(
                [
                    p,
                    e[best],
                    direction,
                    count[best],
                    s[best],
                    len(score),
                    int(np.sum(score * direction >= ref[1])),
                ]
            )
    R = pd.DataFrame(
        results, columns=["days", "epoch", "sign", "n", "score", "eligible", "better"]
    )
    diag = {
        "start": 31,
        "end": 45,
        "periods": len(gridp),
        "sample_days": step,
        "lookup_days": dx,
        "minimum_n": 22,
        "ephemerides": int(R[R.sign == 1].eligible.sum()),
        "above": int(R[R.sign == 1].better.sum()),
        "below": int(R[R.sign == -1].better.sum()),
        "reference": float(ref[1]),
        "max": float(R.score.max()),
        "min": float(R.score.min()),
    }
    prior = []
    for r in R.iloc[np.argsort(-abs(R.score))].itertuples():
        if any(abs(r.days - q[0]) < 0.03 for q in prior):
            continue
        direct, _ = W.matrix(np.array(r.days), np.array(r.epoch))
        prior.append([r.days, r.epoch, r.sign, r.n, r.score, *summarize(direct)])
        if len(prior) >= 24:
            break
    out = pd.DataFrame(
        prior,
        columns=[
            "days",
            "epoch",
            "sign",
            "rough_n",
            "rough_score",
            "n",
            "score",
            "mean",
            "sem",
            "support",
        ],
    )
    out.to_csv(HERE / "alternates192.csv", index=False, float_format="%.9g")
    (HERE / "competition192.json").write_text(json.dumps(diag, indent=2) + "\n")
    print(diag, "cpu", time.process_time() - cputime, flush=True)
    print(out.head().to_string(index=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
