"""Select short-period deep Kepler objects for predicted late timing."""

from pathlib import Path
import pandas as pd, numpy as np, os, requests, hashlib

W = Path(os.environ.get("W", "cache"))
W.mkdir(exist_ok=True)
D = Path(os.environ.get("DYNAMICS", W.parent / "dynamics"))


def verify(r):
    p = D / r.file if (D / r.file).is_file() else W / r.file
    if not p.exists():
        x = requests.get(r.url, timeout=90)
        x.raise_for_status()
        p.write_bytes(x.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest() == r.sha256
    return p


def select():
    s = pd.read_csv("../newworlds/sources.csv").set_index("file", drop=False)
    m = pd.read_csv(verify(s.loc["koi.csv"]), low_memory=False)
    p = pd.read_csv(verify(s.loc["ps"]))
    k = m[
        (m.koi_depth > 4000)
        & (m.koi_period < 7)
        & (m.koi_disposition == "CONFIRMED")
        & (m.koi_kepmag < 15)
    ]
    rows = []
    for a in k.itertuples():
        r = p[
            (abs(p.dec - a.dec) < 0.001)
            & (abs(p.ra - a.ra) < 0.001)
            & (abs(p.pl_orbper / a.koi_period - 1) < 0.001)
        ]
        if len(r) != 1:
            print("skip", a.kepler_name)
            continue
        b = r.iloc[0]
        rows.append(
            [
                a.kepid,
                int(b.tic_id[4:]),
                a.kepoi_name,
                b.pl_name,
                a.koi_period,
                a.koi_time0bk,
                a.koi_duration,
                a.koi_depth,
                a.koi_kepmag,
                a.koi_impact,
                a.ra,
                a.dec,
            ]
        )
    d = pd.DataFrame(
        rows,
        columns="kic tic koi name period epoch duration depth mag impact ra dec".split(),
    )
    d.to_csv("targets.csv", index=False)
    print(d.drop(columns=["ra", "dec"]).to_string(index=False))


if __name__ == "__main__":
    select()


def read_parts(stem):
    return pd.concat(
        [pd.read_csv(f) for f in sorted(Path(".").glob(stem + "_[0-9][0-9].csv"))],
        ignore_index=True,
    )


def write_parts(stem, df):
    for i in range(0, len(df), 500):
        df.iloc[i : i + 500].to_csv(
            f"{stem}_{i // 500:02d}.csv", index=False, float_format="%.11g"
        )
