"""Holczer+2016 reanalysis. Search only at conjunction frequencies fixed by KOI periods."""

import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from acquire import HERE


def read(root):
    raw = pd.read_csv(
        root / "times",
        comment="#",
        sep="\t",
        dtype=str,
        usecols=["KOI", "tn", "O-C", "e_O-C", "f_O-C", "Over", "Out"],
    ).iloc[2:]
    for col in ("KOI", "tn", "O-C", "e_O-C", "Over", "Out"):
        raw[col] = pd.to_numeric(raw[col])
    cat = pd.read_csv(root / "koi.csv", low_memory=False)
    stars = pd.read_csv(HERE / "cohort.csv")
    cat = cat[
        cat.kepid.isin(stars.kepid) & ~cat.koi_disposition.eq("FALSE POSITIVE")
    ].copy()
    cat["KOI"] = cat.kepoi_name.str[1:].astype(float)
    # Published expected transit times have an origin 67 days after BKJD zero.
    raw = raw[raw.KOI.isin(cat.KOI)].copy()
    good = (raw.Out == 0) & (raw.Over == 0) & (raw["f_O-C"] != "*") & (raw["e_O-C"] > 0)
    D = raw[good].copy()
    D["bk"] = D.tn + 67
    print(
        "Rows and KOIs total, used:",
        len(raw),
        raw.KOI.nunique(),
        len(D),
        D.KOI.nunique(),
    )
    return cat, {k: d for k, d in D.groupby("KOI")}


def model(t, y, e, f):
    # Bound the leverage of individual timings and scale errors up to observed scatter.
    h = np.stack(
        [
            np.ones(len(t)),
            (t - 800) / 800,
            np.cos(2 * np.pi * f * t),
            np.sin(2 * np.pi * f * t),
        ],
        axis=1,
    )
    w = 1 / np.maximum(e, 0.5 * np.median(e)) ** 2

    def fit(H, Y, m):
        v = np.linalg.pinv((H[m].T * w[m]) @ H[m])
        b = v @ ((H[m].T * w[m]) @ Y[m])
        return b, v

    mask = np.ones(len(t), bool)
    b, v = fit(h, y, mask)
    residual = (y - h @ b) * np.sqrt(w)
    v *= max(1.0, residual @ residual / (len(y) - 4))
    score = np.sqrt(b[2:] @ np.linalg.pinv(v[2:, 2:]) @ b[2:])
    # Fit early 2/3. Compare fixed-ephemeris sinusoid and linear model in late 1/3.
    train = t < 1100

    def evaluate(m):
        if m.sum() < 10 or (~m).sum() < 4:
            return (np.nan, np.nan)
        b, _ = fit(h, y, m)
        lin, _ = fit(h[:, :2], y, m)
        r = (y - h @ b)[~m] * np.sqrt(w[~m])
        r0 = (y - h[:, :2] @ lin)[~m] * np.sqrt(w[~m])
        return 1 - r @ r / (r0 @ r0), np.sum(abs(r) < abs(r0)) / len(r)

    gain, better = evaluate(train)
    return {
        "n": len(t),
        "amplitude_min": np.linalg.norm(b[2:]),
        "snr": score,
        "c": b[2],
        "s": b[3],
        "gain": gain,
        "better": better,
        "early_n": train.sum(),
        "late_n": (~train).sum(),
    }


def pairs(cat, D):
    rows = []
    for k, g in cat.groupby("kepid"):
        planets = list(g.sort_values("koi_period").itertuples())
        for i, o in itertools.pairwise(planets):
            P, Q = i.koi_period, o.koi_period
            if not (i.KOI in D and o.KOI in D):
                continue
            j = np.argmin([abs(Q / P - t / (t - 1)) for t in range(2, 7)]) + 2
            f = abs(j / Q - (j - 1) / P)
            delta = (Q / P) * (j - 1) / j - 1
            if abs(delta) > 0.055 or not (4 * Q < 1 / f < 1400):
                continue
            if min(len(D[i.KOI]), len(D[o.KOI])) < 20:
                continue
            row = {
                "kic": k,
                "inner": i.KOI,
                "outer": o.KOI,
                "period1": P,
                "period2": Q,
                "j": j,
                "delta": delta,
                "beat_d": 1 / f,
                "both_confirmed": i.koi_disposition == o.koi_disposition == "CONFIRMED",
            }
            vectors = []
            for m, h in [("inner", i), ("outer", o)]:
                d = D[h.KOI]
                result = model(
                    d.bk.to_numpy(), d["O-C"].to_numpy(), d["e_O-C"].to_numpy(), f
                )
                row.update({m + "_" + c: v for c, v in result.items()})
                vectors.append(
                    np.array([result["c"], result["s"]]) / result["amplitude_min"]
                )
            row["cosine"] = vectors[0] @ vectors[1]
            rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    cat, D = read(Path(sys.argv[1]))
    R = pairs(cat, D)
    R["weaker"] = R[["inner_snr", "outer_snr"]].min(axis=1)
    R.sort_values("weaker", ascending=False, inplace=True)
    R.to_csv(HERE / "timing.csv", float_format="%.10g", index=False)
    print(
        R[
            [
                "kic",
                "inner",
                "outer",
                "beat_d",
                "both_confirmed",
                "inner_snr",
                "outer_snr",
                "cosine",
                "inner_gain",
                "outer_gain",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(len(R))
