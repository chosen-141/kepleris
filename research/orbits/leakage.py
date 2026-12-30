"""Project measured stellar modes into the transit-depth estimator."""

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

from profile_fit import K, b, events, exp, outside, series, trap
from tests import load_blind


def operator(t, y, s, q, tag):
    E = list(events((t, y, s, q), b, tag))
    weights = []
    for n, tc, group, x, w, Q, Y in E:
        z = -trap(x, b, exp[tag]) * w
        z -= Q @ (Q.T @ z)
        weights.append(np.column_stack([tc + x, z * w, z * z]))
    T, W, H = np.vstack(weights).T
    return T, W / H.sum()


def design(t, f):
    x = np.outer(t, f) * 2 * np.pi
    return np.column_stack([np.cos(x), np.sin(x)])


def fit(data, f, tag):
    t, y, s, q = data
    T, W = operator(t, y, s, q, tag)
    valid = outside(t, K)
    n = len(f)
    M = np.zeros((2 * n, 2 * n))
    v = np.zeros(2 * n)
    for j in np.array_split(np.flatnonzero(valid), max(1, len(t) // 10000)):
        U = design(t[j], f) / s[j, None]
        M += U.T @ U
        v += U.T @ (y[j] / s[j])
    beta = np.linalg.lstsq(M, v, rcond=1.0e-10)[0].reshape(2, n)
    projection = (W @ design(T, f)).reshape(2, n)
    amplitude = np.linalg.norm(beta, axis=0)
    worst = np.linalg.norm(projection, axis=0) * amplitude
    leak = (projection * beta).sum(axis=0)
    return amplitude, worst, leak


def report():
    rows = []
    tests = []
    for tag in exp:
        cleaned = series(b, tag)
        t, y, s, _q = cleaned
        valid = outside(t, K)
        fr, pow = LombScargle(t[valid], y[valid], s[valid]).autopower(
            samples_per_peak=5,
            minimum_frequency=0.1,
            maximum_frequency=24.45 if tag == "LC" else 80.0,
        )
        freqs = [5.443802333]
        for k in np.argsort(pow)[::-1]:
            if min(abs(np.asarray(freqs) - fr[k])) > 2 / np.ptp(t):
                freqs.append(fr[k])
            if len(freqs) == 25:
                break
        raw = load_blind(tag)
        raw[1] = raw[4]
        raw = raw[:4]
        for name, data, f in [
            ("main", cleaned, np.asarray(freqs)),
            (
                "raw",
                raw,
                np.array([33.41617694, 27.97237461, 40.14373362, 5.443802333]),
            ),
        ]:
            amp, worst, leak = fit(data, f, tag)
            T, W = operator(*data, tag)
            depth = W @ np.interp(T, data[0], data[1])
            tests.append(
                [
                    tag,
                    name,
                    len(f),
                    depth,
                    np.sum(leak),
                    np.sum(worst),
                    depth - np.sum(leak),
                ]
            )
            for j, frq in enumerate(f):
                drift = (frq - np.rint(frq * b.p) / b.p) * np.ptp(t)
                rows.append([tag, name, frq, amp[j], drift, leak[j], worst[j]])
    pd.DataFrame(
        rows,
        columns=[
            "cadence",
            "stage",
            "cycles_d",
            "amplitude_ppm",
            "drift_cycles",
            "leakage_ppm",
            "worst_ppm",
        ],
    ).to_csv("modes.csv", index=False, float_format="%.11g")
    pd.DataFrame(
        tests, columns=["cadence", "stage", "n", "depth", "leak", "bound", "after"]
    ).to_csv("leakage.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    report()
