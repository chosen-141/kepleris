"""Sparse transit injection recovery and withholding tests."""

import sys
import time

import numpy as np
import pandas as pd

from acquire import ROOT
from contrast import contrast
from morphology import judge
from scan import (
    DT,
    GRID,
    compute,
    distance,
    evaluate,
    lib,
    load,
    load_catalog,
    singles,
    summarize,
)


def fake(t, P, epoch, R, M, rp, b):
    k = rp / 109.1 / R
    a = 215.03 * P ** (2 / 3) / 365.25 ** (2 / 3) * M ** (1 / 3) / R
    h = P / np.pi * np.arcsin(np.sqrt(((1 + k) ** 2 - b * b) / (a * a - b * b)))
    diff = (t - epoch + 0.5 * P) % P - 0.5 * P
    m = abs(diff) < h / 2 + DT
    # Small-planet, linearly limb darkened source, exact projected v(t), approximate partial overlap.
    u = diff[m, None] + DT * np.arange(-5, 6)[None, :] / 11
    d = np.sqrt(b * b + (a * a - b * b) * np.sin(2 * np.pi * u / P) ** 2)
    edge = np.clip((1 - d) / k, -1, 1)
    area = (np.arccos(-edge) + edge * np.sqrt(1.0 - edge**2)) / np.pi
    value = (
        k
        * k
        * 1e6
        * (0.42 + 0.58 * np.sqrt(np.maximum(0, 1.0 - d * d)))
        / (1 - 0.58 / 3)
    )
    inject = np.zeros(len(t))
    inject[m] = (area * value).mean(axis=1)
    return inject, h


def bench(X, m, l, k, P, e, h, rp, b, kind, inject=None):
    A = compute(X, m, l, inject=inject)
    V, S, T = evaluate(A, l, k)
    F = singles(V[V.sign == 1])
    Z = summarize(S[(S.sign == 1) & (S.split == 9999.0)])
    close = lambda t: abs((t - e + 0.5 * P) % P - 0.5 * P) < 0.38 * h
    hits = F[close(F.bk)]
    a = Z[close(Z.epoch) & (abs(Z.period / P - 1) < 0.00065)]
    ns = 0
    covered = 0
    t0 = e - P * np.floor((e - GRID[0]) / P)
    for t in np.arange(t0, GRID[-1], P):
        j = round((t - GRID[0]) / DT)
        if 0 <= j < len(GRID):
            ns += 1
            covered += int(A[:, 2, j].max() > 0)
    z = hits.z.max() if len(hits) else 0
    boxes = 0
    clean = 0
    for r in hits[hits.z >= 8].itertuples():
        if judge(X, m, r, inject)["box"]:
            boxes += 1
            clean += contrast(X, m, r, inject)["clean"]
    null = F[np.abs((F.bk - e + 0.25 * P) % P - 0.5 * P) < 0.38 * h]
    return [
        k,
        kind,
        P,
        e,
        h * 24,
        rp,
        b,
        ns,
        covered,
        z,
        (hits.z >= 8).sum(),
        boxes,
        clean,
        (null.z >= 8).sum(),
        a.score.max() if len(a) else 0,
        a["rank"].min() if len(a) else 0,
        T.trials.sum(),
    ]


def run():
    l = lib()
    g, tt = load_catalog()
    while True:
        n = 0
        for r in pd.read_csv(ROOT / "priority.csv").itertuples():
            k = r.kepid
            if not (ROOT / f"{k}.count").exists() or (ROOT / f"{k}.valid").exists():
                continue
            t0 = time.time()
            X = load(k)
            m = distance(X[0], g[k], tt) > 1
            result = []
            rng = np.random.default_rng(621010 + k)
            P = np.exp(rng.uniform(np.log(400), np.log(1600)))
            e = GRID[0] + P * rng.uniform()
            b = 0.8 * rng.uniform()
            for rp in [2, 3, 4, 6]:
                y, h = fake(X[0], P, e, r.rstar, r.mstar, rp, b)
                result.append(bench(X, m, l, k, P, e, h, rp, b, "inject", y))
            d = (
                g[k]
                .query('koi_disposition!="FALSE POSITIVE" and koi_period>=30')
                .nlargest(1, "koi_period")
            )
            for u in d.itertuples():
                m2 = distance(X[0], g[k], tt, u.kepoi_name) > 1
                result.append(
                    bench(
                        X,
                        m2,
                        l,
                        k,
                        u.koi_period,
                        u.koi_time0bk,
                        u.koi_duration / 24,
                        u.koi_prad,
                        -1,
                        u.kepoi_name,
                    )
                )
            out = pd.DataFrame(
                result,
                columns="kic kind period epoch hours radius b n cover peak flags boxes clean nulls score rank trials".split(),
            )
            out.to_csv(ROOT / f"{k}.valid", index=False, float_format="%.10g")
            n += 1
            print(
                k,
                n,
                round(time.time() - t0, 2),
                out.peak.round(1).tolist(),
                out.score.round(1).tolist(),
                flush=True,
            )
        if "--watch" not in sys.argv or (ROOT / "stop").exists():
            break
        time.sleep(10 if n == 0 else 1)


if __name__ == "__main__":
    run()
