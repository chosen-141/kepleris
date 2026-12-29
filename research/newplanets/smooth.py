"""Can a smooth waveform fitted only outside the event predict the repeat flag?"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from analyze import HERE, events, process, split, stats


def harmonics(t, p, e):
    angle = 2 * np.pi * (t - e) / p
    return np.stack(
        [
            np.ones_like(t),
            *[f(j * angle) for j in range(1, 9) for f in (np.cos, np.sin)],
        ],
        axis=1,
    )


def run(root):
    repeats = pd.read_csv(HERE / "repeat.csv")
    koi = pd.read_csv(root / "koi.csv", low_memory=False)
    rows = []
    for k, g in repeats.groupby("kic"):
        data = np.load(root / f"{k}.npz")["X"]
        (t, _q, y, _a, s), (u, j, v, b, z) = split(process(data, koi[koi.kepid == k]))
        for r in g.itertuples():
            p, e, h = r.period, r.epoch, r.days
            A = harmonics(t, p, e)
            B = harmonics(u, p, e)
            outer = abs((t - e + p / 2) % p - p / 2) > h / 2.0
            outside = abs((u - e + p / 2) % p - p / 2) > h / 2.0
            for order in [0, 1, 2, 3, 4, 5, 6, 8]:
                m = 2 * order + 1
                M = A[outer, :m] / s[outer, None]
                condition = np.linalg.cond(M)
                if condition > 20:
                    continue
                beta = np.linalg.lstsq(M, y[outer] / s[outer], rcond=None)[0]
                trend = B[:, :m] @ beta
                change = np.sum(
                    ((v[outside] - trend[outside]) / z[outside]) ** 2
                    - (v[outside] / z[outside]) ** 2
                )
                R = stats(events(np.stack([u, j, v - trend, b, z]), p, e, h, r.sign))
                rows.append([k, r.sign, r.rank, p, order, condition, change, *R[:4]])
    result = pd.DataFrame(
        rows,
        columns=[
            "kic",
            "sign",
            "rank",
            "days",
            "harmonics",
            "condition",
            "outside_delta_chi2",
            "check_n",
            "check_depth",
            "check_se",
            "check_z",
        ],
    )
    result.to_csv(HERE / "smooth.csv", index=False, float_format="%.9g")
    print(
        result[result.sign == 1]
        .pivot(index=["kic", "rank"], columns="harmonics", values="check_z")
        .round(2)
    )
    print(result[result.kic == 4636578].to_string(index=False))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
