"""Conditional free-frequency and nearby-year checks on the one successful transfer."""

import numpy as np
import pandas as pd

from sample import readtimings
from transfer import quarter_starts
from waveform import residual


def evaluate(tag):
    z = readtimings(tag)[1].query("KOI==1170.01")
    z = z[z.e <= 10 * z.e.median()]
    t, y, e = z[["t", "y", "e"]].to_numpy().T
    w = 1 / np.maximum(e, 0.5 * np.median(e))
    X = np.column_stack((np.ones_like(t), t - t.mean()))
    freq = np.r_[
        1 / 203.896454,
        2 / 372.53,
        1 / 166.8,
        np.arange(2 / np.ptp(t), 0.5 / 7.34374, 1 / (12 * np.ptp(t))),
    ]
    phi = 2 * np.pi * np.outer(t - 850.0, freq)
    q = np.digitize(t, quarter_starts())
    ids, b = np.unique(q, return_inverse=True)
    n = 1 << (len(ids) - 1)
    signs = np.ones((n, len(ids)))
    signs[:, 1:] = 1 - 2 * (
        (np.arange(n)[:, None] >> np.arange(len(ids) - 1)[None, :]) & 1
    )
    for label in ["line", "semiannual"]:
        H = (
            X
            if label == "line"
            else np.column_stack([X, np.sin(phi[:, 1]), np.cos(phi[:, 1])])
        )
        Z = H * w[:, None]
        r = residual(Z, w * y)
        S = residual(Z, w[:, None] * np.sin(phi))
        C = residual(Z, w[:, None] * np.cos(phi))
        beta = np.linalg.lstsq(np.column_stack([S[:, 0], C[:, 0]]), r, rcond=None)[0]
        S /= np.maximum(np.linalg.norm(S, axis=0), 1.0e-8)
        C -= S * np.sum(S * C, axis=0)
        C /= np.maximum(np.linalg.norm(C, axis=0), 1.0e-8)
        v = np.eye(len(ids))[b] * r[:, None]
        P = v.T @ S
        Q = v.T @ C
        actual = np.sum(P, axis=0) ** 2 + np.sum(Q, axis=0) ** 2
        maxpower = []
        local = []
        for k in range(0, n, 1024):
            a = signs[k : k + 1024]
            p = (a @ P) ** 2 + (a @ Q) ** 2
            maxpower.append(np.max(p, axis=1))
            local.append(p[:, 0])
        yield {
            "tag": tag,
            "baseline": label,
            "n": len(t),
            "periods": len(freq),
            "permutations": n,
            "amp_min": np.linalg.norm(beta),
            "power": actual[0],
            "p_local": np.mean(np.concatenate(local) >= actual[0] - 1e-7),
            "p_scan": np.mean(np.concatenate(maxpower) >= actual[0] - 1e-7),
            "peak_days": 1 / freq[actual.argmax()],
        }


if __name__ == "__main__":
    pd.DataFrame([x for tag in ["hol", "rowe"] for x in evaluate(tag)]).to_csv(
        "candidate1739.csv", index=False, float_format="%.8g"
    )
