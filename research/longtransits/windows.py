"""Exact set subtraction for the four candidates of Hansen & Dittmann 2026."""

import re
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from acquire import PRE, ROOT, digest, plan, search
from extra import H
from scan import DT, products

# Published T0, adopted contact duration in hours, timing and duration errors in days and hours.
constants = {
    4067925: (1250.105, 11.47, 0.006, 0.13),
    5005121: (554.440, 10.04, 0.02, 0.13),
    5113822: (453.137, 12.75, 0.006, 0.25),
    12406749: (746.550, 11.26, 0.01, 0.25),
}


def read_paper():
    txt = (ROOT / "2608.23425.txt").read_text().splitlines()
    rows = []
    for a in txt:
        if "P = 342.136" in a:
            k = 4067925
        if "P = 515.903" in a:
            k = 5005121
        for p, d in re.findall("P = ([0-9.]+) ± ([0-9.]+)", a):
            if float(p) > 300:
                rows.append((k, float(p), float(d)))
    assert len(rows) == 42
    pd.DataFrame(rows, columns=["kic", "period", "radius_days"]).to_csv(
        "published.csv", index=False
    )


def intervals(t, R, pmin=100.0, pmax=1300.0):
    # t denotes observing times minus anchor. R positive is expanded half-width.
    groups = np.where(np.diff(t) > 2 * R)[0] + 1
    start = t[np.r_[0, groups]] - R
    end = t[np.r_[groups - 1, len(t) - 1]] + R
    x = []
    for n in range(-int(np.abs(t).max() / pmin) - 1, int(np.abs(t).max() / pmin) + 2):
        if n == 0:
            continue
        u, v = (start / n, end / n) if n > 0 else (end / n, start / n)
        for i, j in zip(u, v):
            if j >= pmin and i <= pmax:
                x.append((max(i, pmin), min(j, pmax)))
    a = pmin
    ans = []
    for l, r in sorted(x):
        if l > a:
            ans.append([a, l])
        a = max(a, r)
    if a < pmax:
        ans.append([a, pmax])
    return np.array(ans).reshape(-1, 2)


def proximal(k, files, n=3):
    c = pd.read_csv(PRE / "koi.csv", low_memory=False)
    r = c.query("kepid==@k").iloc[0]
    p = pd.read_csv(ROOT / "priority.csv").iloc[:148].copy()
    o = (p.ra - r.ra) ** 2 * np.cos(np.deg2rad(r.dec)) ** 2 + (p.dec - r.dec) ** 2
    keep = []
    names = {f.split("-")[1] for f in files}
    for i in p.loc[o.sort_values().index, "kepid"]:
        if not (ROOT / f"{i}.count").exists():
            continue
        chosen = [
            f.split(",")[0]
            for f in products(i)
            if f.split("-")[1].split(",")[0] in names
        ]
        if len(chosen) < len(names):
            continue
        keep.append((i, chosen))
        if len(keep) == n:
            return keep
    return keep


def readtimes(files):
    blocks = []
    for f in files:
        with fits.open(search(f), memmap=False) as h:
            d = h[1].data
            a = np.stack(
                [
                    d["TIME"],
                    d["SAP_FLUX"],
                    d["PDCSAP_FLUX"],
                    d["SAP_QUALITY"],
                    d["CADENCENO"],
                ]
            )
            blocks.append(a[:, np.isfinite(a[0])])
    return np.hstack(blocks)


def bridge(k, source, t, pol):
    ans = []
    edges = []
    e, h, _, _ = constants[k]
    h /= 24
    ps = pd.read_csv("published.csv")
    spans = intervals(t - e, 0.5 * (h + DT))
    for p in ps.query("kic==@k").itertuples():
        left, right = p.period - p.radius_days, p.period + p.radius_days
        inter = np.maximum(
            0, np.minimum(spans[:, 1], right) - np.maximum(spans[:, 0], left)
        ).sum()
        covered = 0
        mindist = 1.0e9
        for n in range(-9, 10):
            u = e + n * p.period
            if n == 0 or not 115 < u < 1605:
                continue
            i = np.searchsorted(t, u)
            a = t[i - 1] if i else -1e9
            b = t[i] if i < len(t) else 1e9
            x = np.minimum(u - a, b - u)
            mindist = min(mindist, x)
            nobs = (abs(t - u) < (h + DT) / 2).sum()
            core = (abs(t - u) < h * 0.25).sum()
            edges.append(
                [
                    k,
                    source,
                    pol,
                    p.period,
                    n,
                    u,
                    a if i else np.nan,
                    b if i < len(t) else np.nan,
                    nobs,
                    core,
                ]
            )
            covered += nobs
        ans.append(
            [
                k,
                source,
                pol,
                p.period,
                covered,
                (mindist - (h + DT) / 2) * 24,
                inter / (2 * p.radius_days),
            ]
        )
    return ans, edges


def main():
    if not Path("published.csv").exists():
        read_paper()
    gap = []
    alias = []
    boundary = []
    pair = []
    req = []
    proxies = []
    loc = (
        pd.read_csv(PRE / "koi.csv", low_memory=False)
        .drop_duplicates("kepid")
        .set_index("kepid")
    )
    for k, F in sorted(plan(list(H)).items()):
        e, h, err, dh = constants[k]
        sources = proximal(k, F)
        direct = (ROOT / f"{k}.receipt").exists()
        if direct:
            sources = [(k, F)] + sources
        for f in F:
            req.append([k, f, digest(search(f)) if search(f).exists() else ""])
        for source, files in sources:
            t, s, p, q, cad = readtimes(files)
            star = loc.loc[k]
            src = loc.loc[source]
            ang = np.hypot(
                (star.ra - src.ra) * np.cos(np.deg2rad(star.dec)), star.dec - src.dec
            )
            proxies.append([k, source, len(F), ang, star.ra, star.dec, src.ra, src.dec])
            for name, mask in [
                ("good", np.isfinite(p + s) & (q == 0)),
                ("allSAP", np.isfinite(s)),
            ]:
                v = t[mask]
                if k in [4067925, 5005121]:
                    for label, W in [
                        ("half", 0.5 * h),
                        ("short", h - 2 * dh),
                        ("quoted", h),
                        ("long", h + 2 * dh),
                    ]:
                        g = intervals(v - e, (W / 24 + DT) / 2)
                        for l, r in g:
                            gap.append([k, source, name, label, l, r, r - l])
                    a, b = bridge(k, source, v, name)
                    alias += a
                    boundary += b
                else:
                    spacing = 777.78 if k == 12406749 else 1010.990
                    for n in range(1, int(spacing / 40) + 1):
                        P = spacing / n
                        good = 0
                        bad = 0
                        partial = 0
                        for j in range(-40, 41):
                            if j in (0, n):
                                continue
                            z = e + j * P
                            if 115 <= z <= 1605:
                                nk = (np.abs(v - z) < (h / 24 + DT) * 0.5).sum()
                                good += nk == 0
                                bad += nk >= 0.5 * h / 24 / DT
                                partial += 0 < nk < 0.5 * h / 24 / DT
                        pair.append([k, source, name, n, P, good, partial, bad])
    data = [
        ("proxies", proxies, "kic source n approx_deg ra dec proxy_ra proxy_dec"),
        ("gaps", gap, "kic source policy contact start stop width"),
        ("aliases", alias, "kic source policy period nobs margin_h allowed_fraction"),
        (
            "edges",
            boundary,
            "kic source policy period cycle predicted before after nobs core",
        ),
        ("cycles", pair, "kic source policy cycles period hidden partial seen"),
        ("extra", req, "kic file sha256"),
    ]
    for filename, row, cols in data:
        df = pd.DataFrame(row, columns=cols.split())
        df.to_csv(filename + ".csv", index=False, float_format="%.11g")
        if filename == "gaps":
            print(
                df.query('contact=="quoted"')
                .groupby(["kic", "source", "policy"])
                .agg(count=("start", "size"), shortest=("start", "min"))
            )
        if filename == "cycles":
            print(
                df.query('partial==0 and seen==0 and policy=="allSAP"').to_string(
                    index=False
                )
            )


if __name__ == "__main__":
    main()
