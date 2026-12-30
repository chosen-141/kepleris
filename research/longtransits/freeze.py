"""Assemble a compact text release from complete host-level receipts and studies."""

import numpy as np
import pandas as pd

from acquire import HERE, ROOT
from scan import products


def write(t, name, fmt="%.9g"):
    t.to_csv(name + ".csv", index=False, float_format=fmt)


def collect():
    c = pd.read_csv(ROOT / "priority.csv")
    c = c[c.kepid.isin([int(f.stem) for f in ROOT.glob("*.count")])].copy()
    ids = c.kepid.tolist()
    print("hosts", len(ids))
    for ext in ["comp", "valid", "jump"]:
        missing = [i for i in ids if not (ROOT / f"{i}.{ext}").is_file()]
        if missing:
            raise RuntimeError(f"{len(missing)} {ext} files missing e.g. {missing[0]}")

    def read(ext):
        frames = [pd.read_csv(ROOT / f"{k}.{ext}") for k in ids]
        return pd.concat([t for t in frames if len(t)], ignore_index=True)

    f = []
    stats = []
    prior = set(c.loc[c.prior, "kepid"])
    cached = "kplr011192998-2009166043257_llc.fits"
    for k in ids:
        files = products(k)
        for line in files:
            filename, sha = line.split(",")
            f.append(
                [
                    k,
                    filename,
                    sha,
                    "previous"
                    if k in prior
                    else ("cached" if filename == cached else "download"),
                ]
            )
        _, n, m = map(int, (ROOT / f"{k}.count").read_text().split(","))
        z = pd.read_csv(ROOT / f"{k}.tally")
        u = pd.read_csv(ROOT / f"{k}.jump")
        stats.append(
            [
                len(files),
                n,
                m,
                int(z.valid.sum() / 4),
                int(z.seeds.sum() / 2),
                int(z.trials.sum()),
                int((ROOT / f"{k}.nedge").read_text()),
            ]
        )
    c[["files", "cadences", "used", "local", "seeds", "trials", "edge_trials"]] = (
        np.array(stats)
    )
    write(c, "cohort", "%.11g")
    for j, i in enumerate(range(0, len(f), 900)):
        write(
            pd.DataFrame(f[i : i + 900], columns=["kic", "file", "sha256", "origin"]),
            f"files_{j}",
        )
    a = read("comp")
    flagged = a[a.z >= 8].copy().sort_values(["sign", "z"], ascending=[False, False])
    write(flagged, "singles", "%.7g")
    diag = []
    for th in [5.8, 6, 7, 8, 9, 10, 12]:
        for sign in [1, -1]:
            b = a[(a.sign == sign) & (a.z >= th)]
            keep = b[b.box & (b.clean == True)]
            diag.append(
                [
                    th,
                    sign,
                    len(b),
                    b.kic.nunique(),
                    b.box.sum(),
                    len(keep),
                    keep.kic.nunique(),
                ]
            )
    write(
        pd.DataFrame(
            diag, columns="cut sign events stars box clean cleanstars".split()
        ),
        "counts",
    )
    epoch = []
    for r in flagged.itertuples():
        adj = a[(a.kic != r.kic) & (a.z >= 5.8) & (abs(a.bk - r.bk) < 0.5)]
        epoch.append(
            [
                r.kic,
                r.sign,
                r.bk,
                adj.kic.nunique(),
                adj[adj.sign == r.sign].kic.nunique(),
                adj.z.max() if len(adj) else 0,
            ]
        )
    write(
        pd.DataFrame(epoch, columns="kic sign bk near same maxz".split()), "neighbors"
    )
    p = read("pair")
    # Preserve the top independent clock per star, sign and split, plus all extreme test values.
    pc = "kic sign split rank width epoch period score fit_z fit_n fit_pos fit_drop fit_depth fit_sap test_n test_pos test_z test_depth test_sap".split()
    leaders = p[(p["rank"] == 1) | (p.test_z >= 2.5) | (p.score >= 10)].copy()
    write(leaders[pc], "clocks", "%.7g")
    diag = []
    for (split, sign), b in p.groupby(["split", "sign"]):
        for top in [1, 5]:
            u = b[b["rank"] <= top]
            v = u[u.test_n > 0]
            diag.append(
                [
                    split,
                    sign,
                    top,
                    len(u),
                    u.kic.nunique(),
                    u.score.max(),
                    (u.score >= 8).sum(),
                    len(v),
                    (v.test_z >= 2.5).sum(),
                    v.test_z.max(),
                ]
            )
    write(
        pd.DataFrame(
            diag,
            columns="split sign top clocks stars best above8 testable above2p5 testmax".split(),
        ),
        "clock_counts",
    )
    t = read("valid")
    write(t, "benchmark", "%.8g")
    s = read("jump")
    u = s.sort_values(["score", "start", "end"], ascending=False).drop_duplicates(
        ["kic", "sign"]
    )
    write(u, "jumps", "%.9g")
    # Inputs include archived catalog URLs and the public manifest.
    refs = pd.concat(
        [
            pd.read_csv(HERE.parent / "newplanets" / p)
            for p in ["catalogs.csv", "references.csv"]
        ]
    )
    write(
        refs[
            refs.file.isin(
                [
                    "koi.csv",
                    "stellar",
                    "manifest.gz",
                    "times",
                    "ps",
                    "tce.csv",
                    "variables",
                    "toi",
                ]
            )
        ],
        "sources",
    )
    print(
        c.groupby("prior")["files cadences used local seeds trials edge_trials".split()]
        .sum()
        .to_string()
    )
    print(pd.read_csv("counts.csv").query("cut==8").to_string(index=False))
    print(pd.read_csv("clock_counts.csv").to_string(index=False))
    print("benchmark trials", t.trials.sum())
    for label, g in t.groupby(
        np.where(t.kind == "inject", t.radius.astype(str), "known")
    ):
        print(
            label,
            len(g),
            int((g.cover > 0).sum()),
            int((g.cover > 1).sum()),
            *(
                (g[col] > 0).sum()
                for col in ["flags", "boxes", "clean", "nulls", "rank"]
            ),
            int((g.score >= 8).sum()),
        )


if __name__ == "__main__":
    collect()
