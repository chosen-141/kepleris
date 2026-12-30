"""Repeat the within-quarter family screen at 100 artificial sampling rates.

Only the binary decision p*1277 < 0.05 is needed. If two distinct single-quarter
reversals already match the measured statistic the decision must be negative.
Enumerate all sign choices in every remaining case.
"""

import numpy as np
import pandas as pd

from transfer import for_each


def vectors(d, offset):
    q, t, p, e, y = [d[n] for n in ("q", "t", "phase", "e", "dif")]
    z = np.zeros((17, len(offset), 2))
    M = np.zeros((len(offset), 2, 2))
    for j in range(1, 18):
        h = q == j
        if sum(h) < 4:
            continue
        v = 1 / np.maximum(e[h], 0.5 * np.median(e[h]))
        x = t[h] - t[h].mean()
        X = np.column_stack((v, v * x))
        Q = np.linalg.qr(X)[0]
        a = 2 * np.pi * ((p[h, None] + np.outer(t[h] - 860, offset)) % 1)
        S = np.sin(a) * v[:, None]
        C = np.cos(a) * v[:, None]
        S -= Q @ (Q.T @ S)
        C -= Q @ (Q.T @ C)
        w = y[h] * v
        w -= Q @ (Q.T @ w)
        z[j - 1, :, 0] = w @ S
        z[j - 1, :, 1] = w @ C
        M[:, 0, 0] += np.sum(S**2, axis=0)
        M[:, 0, 1] += np.sum(S * C, axis=0)
        M[:, 1, 1] += np.sum(C**2, axis=0)
    M[:, 1, 0] = M[:, 0, 1]
    vals, V = np.linalg.eigh(M)
    R = V @ ((np.maximum(vals, 1.0e-11) ** -0.5)[:, :, None] * V.transpose(0, 2, 1))
    R[vals[:, 0] < 1.0e-11] = 0.0
    return np.einsum("qli,lij->qlj", z, R)


def main():
    q = pd.read_csv("quarter_null.csv").set_index("koi")
    offset = np.r_[0.0, -np.arange(1, 51), np.arange(1, 51)] * 0.00987
    N = 1 << 16
    assert 0.05 * N / len(q) > 2 and 0.05 * N / len(q) < 3
    signs = np.ones((N, 17))
    signs[:, 1:] = 1 - 2 * ((np.arange(N)[:, None] >> np.arange(16)[None, :]) & 1)
    totals = np.zeros(len(offset), int)
    final = np.zeros_like(totals)
    for k, r, d in for_each():
        G = vectors(d, offset)
        v = G.sum(axis=0)
        power = np.sum(v * v, axis=1)
        thresh = power - 1.0e-8
        cheap = np.sum(
            np.sum((v[None, :, :] - 2 * G) ** 2, axis=2) >= thresh[None, :], axis=0
        )
        possible = np.flatnonzero(cheap < 2)
        passed = np.zeros(len(offset), bool)
        for j in possible:
            val = signs @ G[:, j, :]
            passed[j] = np.sum(np.sum(val**2, axis=1) >= thresh[j]) <= 2
        assert passed[0] == (q.loc[k, "p_bonf"] < 0.05)
        totals += passed.astype(int)
        final[possible] += 1
    pd.DataFrame(
        {
            "offset": offset,
            "tested": len(q),
            "fully_enumerated": final,
            "passed": totals,
        }
    ).to_csv("quarter_controls.csv", index=False, float_format="%.6g")
    print(
        "Measured, control max, control sum, exact enumerations",
        totals[0],
        max(totals[1:]),
        sum(totals[1:]),
        sum(final),
    )


if __name__ == "__main__":
    main()
