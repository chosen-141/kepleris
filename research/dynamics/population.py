"""Whole-host confidence intervals, phase controls and sensitivity to model choices."""

import numpy as np
import pandas as pd

from obtain import D
from waveform import survey


def aggregate(df, group, tag, label, rng, draws, field="score"):
    g = df.groupby("kic")[field].mean().dropna()
    x = g.values
    n = len(g)
    sims = []
    resamp = []
    for i in range(0, draws, 500):
        signs = rng.integers(0, 2, (500, n), dtype=np.int8) * 2 - 1
        sims.append(signs @ x / n)
        if i < 20000:
            resamp.append(rng.choice(x, (500, n)).mean(axis=1))
    hits = np.sum(np.concatenate(sims) >= x.mean() - 1.0e-12)
    lo, hi = np.percentile(np.concatenate(resamp), [2.5, 97.5])
    return {
        "timings": tag,
        "model": label,
        "group": group,
        "field": field,
        "comparisons": len(df),
        "hosts": n,
        "hosts_positive": sum(x > 0),
        "targets": df.target.nunique(),
        "epochs": df.drop_duplicates("target").n.sum(),
        "mean": x.mean(),
        "se": x.std(ddof=1) / np.sqrt(n),
        "lo": lo,
        "hi": hi,
        "replicates": draws,
        "exceed": hits,
        "p_plus": (1 + hits) / (1 + draws),
        "worst_leave_one": (x.sum() - x.max()) / (n - 1),
        "removed_kic": g.idxmax(),
    }


def compact(tag, df):
    cols = [
        "kic",
        "target",
        "perturber",
        "target_name",
        "name",
        "n",
        "j",
        "m",
        "se",
        "score",
        "quad",
        "noncentral",
        "scale",
        "old",
        "mref",
        "robust",
    ]
    df[cols].to_csv(f"{tag}_signed.csv", index=False, float_format="%.7g")


def masks(df, more=False):
    yield "all", df
    yield "untagged", df[~df.old]
    yield "tagged", df[df.old]
    if more:
        yield "confirmed", df[df.stable]
        yield "H17_robust", df[df.robust]
        yield "no_H17", df[~df.H17.groupby(df.kic).transform("max")]
        yield "tight", df[(df.scale < 2.0) & (df.noncentral >= 14) & (df.n >= 35)]
        yield "less_than_2", df[df.ratio < 2.0]
        yield "at_least_2", df[df.ratio >= 2.0]


def main():
    rng = np.random.default_rng(160525)
    results = []
    details = []
    variants = []
    for tag in ["hol", "rowe"]:
        direct = pd.read_csv(D / f"scores_{tag}.csv")
        compact(tag, direct)
        for label, opt in [
            ("base", {}),
            ("all_times", {"cut": 0}),
            ("wide_mask", {"cut": 1.5}),
            ("more_terms", {"nterms": 60}),
            ("second_harmonic", {"nuis": 2}),
            ("slow_aliases", {"nuis": 3, "poly": 2}),
            ("first_half", {"subset": "early"}),
            ("second_half", {"subset": "late"}),
        ]:
            df = direct if not opt else pd.DataFrame(survey(tag, **opt))
            print(tag, label, len(df), flush=True)
            for group, x in masks(df, label == "base"):
                for field in ["score", "quad"] if label == "base" else ["score"]:
                    draws = 100000 if label == "base" else 10000
                    results.append(aggregate(x, group, tag, label, rng, draws, field))
            x = df[
                df.target.isin(
                    [
                        157.02,
                        157.03,
                        209.02,
                        523.01,
                        523.02,
                        377.02,
                        1576.02,
                        152.01,
                        972.01,
                        2007.01,
                        2007.02,
                        645.02,
                    ]
                )
            ]
            details.append(x.assign(timings=tag, model=label))
            if label in ["first_half", "second_half"]:
                variants.append(df.assign(timings=tag, model=label))
    pd.DataFrame(results).to_csv("population.csv", index=False, float_format="%.8g")
    pd.concat(details)[
        [
            "timings",
            "model",
            "target",
            "perturber",
            "name",
            "n",
            "m",
            "se",
            "score",
            "quad",
            "scale",
        ]
    ].to_csv("sensitivity.csv", index=False, float_format="%.6g")
    g = pd.concat(variants)
    h = g[g.model.eq("first_half")].merge(
        g[g.model.eq("second_half")],
        on=["timings", "target", "perturber", "kic", "old"],
        suffixes=("_early", "_late"),
    )
    h["positive"] = h.score_late > 0
    # Train one sided on early score; report on the subset with sufficient data in both halves.
    h[h.score_early >= 2.0][
        [
            "timings",
            "kic",
            "target",
            "perturber",
            "old",
            "n_early",
            "n_late",
            "score_early",
            "score_late",
        ]
    ].to_csv("split.csv", index=False, float_format="%.7g")
    print(
        h[h.score_early >= 2]
        .groupby(["timings", "old"])["score_late"]
        .agg(["size", "mean", "median"])
    )


if __name__ == "__main__":
    main()
