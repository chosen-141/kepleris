"""Joint sky localization by projecting each differenced stamp onto calibrated cores."""

from locate import OUT, PHASES, QUARTERS, neighbors, process, project, stacks, robust
import numpy as np
import pandas as pd
import sys
from pathlib import Path


def saved(cache, method):
    out = {}
    for q in QUARTERS:
        d = dict(np.load(cache / f"{method}{q}.npz"))
        for ph in PHASES:
            k, V = stacks(d, ph)
            out[q, ph] = (d, k, robust(V).reshape(len(k), -1))
    return out


def stats(method, frames):
    target, z, g = neighbors()
    steps = np.arange(-5.0, 5.01, 0.125)
    u, v = np.meshgrid(steps, steps)
    xy = np.stack([u.ravel(), v.ravel()], axis=1)
    offsets = np.vstack([xy, g[["east", "north"]].to_numpy()])
    templates = {q: project(frames[q, 0.0][0], offsets, z) for q in QUARTERS}
    rng = np.random.default_rng(2437884)
    rows = []
    for ph in PHASES:
        groups = []
        for q in QUARTERS:
            d, k, W = frames[q, ph]
            groups.append((k, W @ templates[q].T))
        losses = np.concatenate([A for _, A in groups])
        score = losses.mean(0)
        best = np.argmax(score[: len(xy)])
        base = losses[:, len(xy)]
        e, n = xy[best]
        row = dict(
            method=method,
            phase=ph,
            events=len(base),
            positive=int((base > 0).sum()),
            matched=base.mean(),
            sem=base.std(ddof=1) / np.sqrt(len(base)),
            east=e,
            north=n,
            radius=np.hypot(e, n),
            peak=score[best],
        )
        for parity in [0, 1]:
            val = np.concatenate([A[k % 2 == parity, len(xy)] for k, A in groups])
            row["odd" if parity else "even"] = val.mean()
            row["odd_sem" if parity else "even_sem"] = val.std(ddof=1) / np.sqrt(
                len(val)
            )
        if ph in [0.0, 0.5, 0.50625]:
            loc = []
            for _ in range(10):
                s = np.zeros((100, len(xy)))
                for k, A in groups:
                    count = rng.multinomial(
                        len(A), np.full(len(A), 1 / len(A)), size=100
                    )
                    s += count @ A[:, : len(xy)]
                loc.extend(xy[s.argmax(1)])
            loc = np.array(loc)
            radii = np.linalg.norm(loc - [e, n], axis=1)
            row.update(
                boot68=np.quantile(radii, 0.68),
                boot95=np.quantile(radii, 0.95),
                edge_draws=np.sum((abs(loc) == 5).any(1)),
            )
            nm = {0.0: "primary", 0.5: "secondary", 0.50625: "late"}[ph]
            test = losses[:, len(xy) :]
            g[nm] = test.mean(0)
            diff = base[:, None] - test
            g[nm + "_gap"] = diff.mean(0)
            g[nm + "_gap_sem"] = diff.std(0, ddof=1) / np.sqrt(len(base))
        rows.append(row)
    return pd.DataFrame(rows), g


if __name__ == "__main__":
    all_rows = []
    for method in ["raw", "residual"]:
        frames = (
            saved(Path(sys.argv[1]), method) if len(sys.argv) > 1 else process(method)
        )
        table, g = stats(method, frames)
        all_rows.append(table)
        if method == "raw":
            g.to_csv(OUT / "neighbors.csv", index=False, float_format="%.11g")
    results = pd.concat(all_rows)
    print(results.round(3).to_string(index=False))
    results.to_csv(OUT / "joint.csv", index=False, float_format="%.8g")
