"""Correlated-noise controls and injection sensitivity for the short-period scans."""

import numpy as np
import pandas as pd
from pathlib import Path
import argparse
from scan import interval, grid, project, scan
from series import ROOT, mad


def null(cache, r, fast, rng):
    H = np.load(cache / f"{'f' if fast else ''}{r.event}.npy")
    m = interval(H, fast)
    t, y = H[m, :2].T
    info, (fit, D, f, power, V, W, Q) = scan(t, y, fast)
    assert np.isclose(info["score"], r.score)
    n = len(y)
    ntrial = 20000
    # Condition on the observed time grid and the fitted innovation covariance.
    # Gaussian OU noise after exact whitening reduces to iid draws.
    count = 0
    for k in range(ntrial // 250):
        Z = project(rng.normal(size=(n, 250)), Q)
        peaks = np.max((V.T @ Z) ** 2 + (W.T @ Z) ** 2, axis=0) / np.sum(Z * Z, axis=0)
        count += np.sum(peaks >= r.power)
    return [r.event, r.rho, r.score, len(f), count, ntrial, (1 + count) / (1 + ntrial)]


def run(cache):
    rng = np.random.default_rng(206556679)
    summary = []
    controls = []
    injections = []
    changes = []
    for fast, name in [(False, "slow"), (True, "fast")]:
        T = pd.read_csv(ROOT / (name + "_scan.csv"))
        D = pd.read_csv(cache / (name + "_all.csv"))
        r = next(T.itertuples())
        summary.append([name, len(T), *null(cache, r, fast, rng)])
        for o, g in D.groupby("offset"):
            controls.append(
                [
                    name,
                    o,
                    len(g),
                    g.score.median(),
                    g.score.max(),
                    (g.score >= r.score - 1e-6).sum(),
                ]
            )
        h = np.load(cache / f"{'f' if fast else ''}{r.event}.npy")
        m = interval(h, fast)
        for delay in [0, 4, 8, 12]:
            t, y = h[m & (h[:, 0] >= grid(fast)[0] + delay - 0.05), :2].T
            for variant in [False, True]:
                a, _ = scan(t, y, fast, variant)
                changes.append([name, r.event, delay, variant, a["period"], a["score"]])
        # 64 pre-event windows selected at random, fixed seed. Tests all use same
        # control at each contrast, one random phase and period per window.
        for event in rng.choice(
            D.loc[D.offset == -240, "event"], size=64, replace=False
        ):
            H = np.load(cache / f"{'f' if fast else ''}{event}.npy")
            m = interval(H, fast, -240.0)
            t, y = H[m, :2].T
            _, span, pmin, pmax, _ = grid(fast)
            freq = rng.uniform(1 / pmax, 1 / pmin)
            draw = np.sin(2 * np.pi * freq * t + rng.uniform(0, 2 * np.pi))
            noise = mad(np.diff(y)) / np.sqrt(2)
            for factor in [0, 0.5, 1.0, 2.0, 3.0]:
                a, _ = scan(t, y + factor * noise * draw, fast)
                ok = (a["score"] >= r.score) & (
                    abs(1 / a["period"] - freq) < 0.5 / span
                )
                injections.append(
                    [name, event, factor, freq, a["period"], a["score"], int(ok)]
                )
    for name, rows, cols in [
        (
            "stationary",
            summary,
            "scan n_windows event rho score n_freq pass_null draws conditional_tail",
        ),
        ("controls", controls, "scan offset n median_score max_score as_high"),
        (
            "injections",
            injections,
            "scan event multiplier cycles_min recovered_period score pass_rule",
        ),
        ("trimming", changes, "scan event delay_min alternate period score"),
    ]:
        F = pd.DataFrame(rows, columns=cols.split())
        F.to_csv(ROOT / (name + ".csv"), index=False, float_format="%.9g")
        if name == "injections":
            print(F.groupby(["scan", "multiplier"]).pass_rule.sum())
        else:
            print(F.round(5).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("cache", type=Path)
    run(p.parse_args().cache)
