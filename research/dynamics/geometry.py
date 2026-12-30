"""Test the predicted direction of the cadence term on less prominent KOIs."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from obtain import D
from transfer import design, for_each


def partial(s):
    t, e, q, y, p = [s[k] for k in ("t", "e", "q", "dif", "phase")]
    G = np.zeros((17, 2))
    M = np.zeros((2, 2))
    for j in range(1, 18):
        h = q == j
        if h.sum() < 4:
            continue
        A, b = design(t[h], e[h], p[h], y[h])
        G[j - 1] = A.T @ b
        M += A.T @ A
    if min(np.linalg.eigvalsh(M)) < 1e-11:
        return
    contributions = G @ np.linalg.inv(M)
    coef = contributions.sum(axis=0)
    z = coef / np.linalg.norm(contributions, axis=0)
    return coef * 60, z


def make():
    a = pd.read_csv("quarter_null.csv").set_index("koi")
    k = pd.read_csv(D / "koi.csv", low_memory=False)
    k.index = k.kepoi_name.str[1:].astype(float)
    cadence = json.loads(Path("clock.json").read_text())["cadence_minutes"]
    rows = []
    for label, r, s in for_each():
        d = k.loc[label]
        T14 = d.koi_duration * 60
        b = d.koi_impact
        rad = d.koi_ror
        if not np.isfinite(T14 + b + rad) or not (0 <= b < 1 and rad > 0):
            continue
        w = T14 / cadence * np.sqrt((1 - b * b) / ((1 + rad) ** 2 - b * b))
        proj = partial(s)
        if proj is None:
            continue
        co, z = proj
        rows.append(
            {
                "kic": r.kic,
                "koi": label,
                "n": len(s["t"]),
                "selected": a.loc[label].p_bonf < 0.05,
                "T14": T14 / cadence,
                "b": b,
                "k": rad,
                "width": w,
                "factor": np.cos(np.pi * w),
                "sin_s": co[0],
                "cos_s": co[1],
                "sine": z[0],
                "cosine": z[1],
            }
        )
    a = pd.DataFrame(rows)
    a.to_csv("geometry.csv", index=False, float_format="%.7g")
    return a


def infer(a, group, component, model):
    rng = np.random.default_rng(4073)
    c = (
        a.factor
        if model == "edges"
        else np.cos(np.pi * a.T14)
        if model == "duration"
        else np.ones(len(a))
    )
    y = c * a[component]
    x = y.groupby(a.kic).mean().values
    shared = np.sum(y > 0)
    n = len(x)
    sims = 200000
    high = 0
    sample = []
    for i in range(0, sims, 500):
        signs = rng.integers(0, 2, (500, n), dtype=np.int8) * 2 - 1
        high += np.sum(signs @ x >= x.sum() - 1.0e-8)
        if i < 20000:
            sample.append(rng.choice(x, (500, n)).mean(axis=1))
    return {
        "group": group,
        "term": component,
        "rule": model,
        "n": len(a),
        "hosts": n,
        "positive": shared,
        "mean": x.mean(),
        "se": x.std(ddof=1) / np.sqrt(n),
        "leave_one": (x.sum() - x.max()) / (n - 1),
        "low": np.percentile(np.concatenate(sample), 2.5),
        "high": np.percentile(np.concatenate(sample), 97.5),
        "draws": sims,
        "exceed": high,
        "p": (1 + high) / (sims + 1),
    }


def main():
    a = make()
    print(a[a.selected].round(2).to_string(index=False), flush=True)
    prior = a.selected.groupby(a.kic).transform("max")
    x = a[~a.selected]
    groups = {
        "complement": x,
        "selected": a[a.selected],
        "all": a,
        "separate_hosts": a[~prior],
        "n_ge_100": x[x.n >= 100],
        "no_strong": a[
            ~a.koi.isin(pd.read_csv("quarter_null.csv").query("q_bh<0.05").koi)
        ],
        "non_grazing": x[(x.b + x.k) < 1],
    }
    rows = []
    for group, b in groups.items():
        for term in ["sine", "cosine"]:
            for rule in (
                ["edges", "duration", "constant"]
                if group == "complement"
                else ["edges"]
            ):
                ans = infer(b, group, term, rule)
                print(
                    group,
                    term,
                    rule,
                    ans["n"],
                    ans["positive"],
                    ans["mean"],
                    ans["p"],
                    flush=True,
                )
                rows.append(ans)
    pd.DataFrame(rows).to_csv("geometry_test.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    main()
