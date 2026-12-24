"""Secondary tests using the measured primary image as a spatial template."""

from locate import OUT, QUARTERS, stacks, robust, P, T0
from joint import saved
from pathlib import Path
import numpy as np
import pandas as pd
import sys


def measure(frames):
    rows = []
    for q in QUARTERS:
        d, k, W = frames[q, 0.0]
        target = W.mean(0)
        target -= target.mean()
        template = target / (target @ target)
        t = d["t"]
        flux = d["A"].reshape(len(t), -1) @ template
        for ph in np.arange(160) / 160:
            centers = T0 + P * (np.arange(-1, 355) + ph)
            keep = (centers > t[0]) & (centers < t[-1])
            centers = centers[keep]
            edges = t.searchsorted(
                centers[:, None] + [-0.16, -0.08, -0.025, 0.025, 0.08, 0.16]
            )
            for tc, (a, b, c, e, f, g) in zip(centers, edges):
                if min(b - a, e - c, g - f) < 2:
                    continue
                frac = (t[c:e].mean() - t[a:b].mean()) / (t[f:g].mean() - t[a:b].mean())
                depth = (
                    (1 - frac) * flux[a:b].mean()
                    + frac * flux[f:g].mean()
                    - flux[c:e].mean()
                )
                rows.append((q, ph, depth))
    return pd.DataFrame(rows, columns=["q", "phase", "relative_depth"])


def all_phases(cache):
    rows = []
    for m in ["raw", "residual"]:
        a = measure(saved(cache, m))
        agg = (
            a.groupby("phase")
            .relative_depth.agg(["size", "mean", "sem", "median"])
            .reset_index()
        )
        agg["method"] = m
        rows.append(agg)
        ctrl = agg[
            np.minimum(abs(agg.phase - 0.5), np.minimum(agg.phase, 1 - agg.phase)) * P
            > 0.20
        ]
        print(
            m,
            "control count, maximum, sd",
            len(ctrl),
            ctrl["mean"].max(),
            ctrl["mean"].std(),
        )
        print(agg[abs(agg.phase - 0.5) < 0.02].round(4).to_string(index=False))
        print(
            a[a.phase == 0.5].groupby("q").relative_depth.agg(["size", "mean", "sem"])
        )
    pd.concat(rows).to_csv(OUT / "profile.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    all_phases(Path(sys.argv[1]))
