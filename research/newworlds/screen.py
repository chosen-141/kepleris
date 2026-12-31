"""Retrieve published Kepler time series and screen for changes in transit width."""

import pandas as pd, numpy as np
import os, hashlib, requests
from pathlib import Path

V = Path(os.environ.get("V", "cache"))
V.mkdir(parents=True, exist_ok=True)
D = Path(os.environ.get("DYNAMICS", V.parent / "dynamics"))


def digest(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def inputs():
    for r in pd.read_csv("sources.csv").itertuples():
        if r.file not in ["times", "koi.csv"]:
            continue
        p = D / r.file if (D / r.file).exists() else V / r.file
        if not p.exists():
            a = requests.get(r.url, timeout=90)
            a.raise_for_status()
            p.write_bytes(a.content)
        assert digest(p) == r.sha256
        if r.file == "times":
            with open(p) as f:
                k = next(i for i, z in enumerate(f) if z.startswith("KOI\t"))
            t = pd.read_csv(
                p,
                sep="\t",
                skiprows=[*range(k), k + 1, k + 2],
                na_values=[" "],
                skipinitialspace=True,
            )
        else:
            m = pd.read_csv(p, low_memory=False)
    m["KOI"] = m.kepoi_name.str[1:].astype(float)
    t["time"] = t.tn + 67
    t["q"] = np.searchsorted(
        [
            131,
            169,
            258,
            351,
            444,
            540,
            630,
            735,
            808,
            906,
            1000,
            1100,
            1181,
            1270,
            1375,
            1470,
            1559,
        ],
        t.time,
    )
    return m.set_index("KOI"), t


def fit(x, y, se, q, season):
    X = (
        np.column_stack([x, np.eye(4)[q % 4]])
        if season
        else np.column_stack([x, np.ones(len(x))])
    )
    w = 1 / (se**2 + np.median(se) ** 2 / 4)
    for repeat in range(4):
        Z = X.T * w
        B = np.linalg.pinv(Z @ X)
        vec = B @ Z @ np.nan_to_num(y)
        r = y - X @ vec
        if repeat < 3:
            s = np.maximum(1.48 * np.median(abs(r)), se)
            w = np.minimum(1, 2.5 * s / np.maximum(1e-12, abs(r))) / (
                se**2 + np.median(se) ** 2 / 4
            )
    sr = np.linalg.norm(np.bincount(q, B[0] @ Z * r)) * np.sqrt(
        len(set(q)) / (len(set(q)) - 1)
    )
    ss = np.sqrt(abs(B[0, 0]) * max(1, np.average(r**2 * w)))
    return vec[0], max(sr, ss)


def run():
    m, z = inputs()
    print(len(z), z.TDV.count())
    z = z[
        (z.Out == 0)
        & (z.Over == 0)
        & (z.f_TDV != "*")
        & (z.e_TDV > 0)
        & (z.e_TDV < 0.40)
        & (abs(z.TDV) < 0.55)
    ]
    out = []
    for k, d in z.groupby("KOI"):
        if (
            not k in m.index
            or len(d) < 20
            or d.q.nunique() < 10
            or d.time.max() - d.time.min() < 1150
        ):
            continue
        r = m.loc[k]
        x = (d.time.values - 800) / 365.25
        q = d.q.values
        e = d.e_TDV.values
        y = d.TDV.values
        t, s = fit(x, y, e, q, True)
        a, b = fit(x, y, e, q, False)
        td, pd0 = fit(
            x,
            np.nan_to_num(d.TPV.values),
            np.nan_to_num(d.e_TPV.values, nan=1.0),
            q,
            True,
        )
        out.append(
            [
                k,
                r.kepid,
                r.kepler_name,
                r.koi_disposition,
                r.koi_period,
                r.koi_kepmag,
                r.koi_depth,
                r.koi_duration,
                r.koi_prad,
                r.koi_impact,
                len(d),
                len(set(q)),
                t,
                s,
                t / s,
                a / b,
                t * 60 * r.koi_duration,
                td,
                td / pd0 if pd0 else 0,
                r.ra,
                r.dec,
            ]
        )
    x = pd.DataFrame(
        out,
        columns="koi kic name status period mag ppm hours radius impact n quarters width_rate error z rawz min_yr depth_rate depthz ra dec".split(),
    ).sort_values("z", key=abs, ascending=False)
    print(len(x), x.status.value_counts())
    print(
        x[x.status != "FALSE POSITIVE"]
        .head(22)
        .iloc[:, :17]
        .round(4)
        .to_string(index=False)
    )
    for j in range(0, len(x), 500):
        x.iloc[j : j + 500].to_csv(
            f"screen{j // 500}.csv", index=False, float_format="%.8g"
        )


if __name__ == "__main__":
    run()
