"""Photometric repeat tests for the site, conditioning on the uneven PS1 passband coverage."""

import numpy as np
import pandas as pd


def test(z, center):
    phase = z.phase.to_numpy()
    inside = abs((phase[None, :] - center[:, None] + 0.5) % 1 - 0.5) < 0.06
    good = inside.sum(axis=1) == inside[0].sum()
    inside = inside[good]
    rows = []
    for metric in ["raw", "band", "night", "weighted"]:
        score = np.zeros(len(inside))
        A = z.resid.values
        if metric == "raw":
            score = np.array([np.median(A[~m]) - np.median(A[m]) for m in inside])
        else:
            y = A - z.groupby("b").resid.transform("median").to_numpy()
            weights = np.ones(len(y))
            if metric == "night":
                weights = (
                    1 / z.groupby(np.floor(z.mjd)).resid.transform("size").to_numpy()
                )
            if metric == "weighted":
                weights = 1 / np.maximum(z.scale.to_numpy(), 0.012) ** 2
            w = inside * weights
            score = -np.sum(w * y, axis=1) / w.sum(axis=1)
        rows.append(
            dict(
                filter="quality" if len(z) < 60 else "all fitted",
                method=metric,
                n=len(z),
                mid=inside[0].sum(),
                delta=score[0],
                eligible_shifts=len(score) - 1,
                as_large=(score[1:] >= score[0] - 1e-10).sum(),
            )
        )
    return rows


if __name__ == "__main__":
    D = pd.read_csv("epochs.csv")
    c = (np.arange(10000) / 10000 + 0.5) % 1
    T = pd.DataFrame(test(D[D.keep], c) + test(D, c))
    T.to_csv("placebo.csv", index=False, float_format="%.7f")
