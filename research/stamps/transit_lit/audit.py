"""Reconstruct ephemeris and host offsets for V31 and the nearby KOI-4909."""

from pathlib import Path
import argparse
import hashlib
import csv
import io
import json
from urllib.parse import urlparse, parse_qs

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).parent
SID = 2051293427302195584


def get(cache):
    cache.mkdir(exist_ok=True, parents=True)
    for r in pd.read_csv(ROOT / "sources.csv").itertuples():
        path = cache / r.file
        if not path.exists():
            response = requests.get(r.url, timeout=75)
            response.raise_for_status()
            path.write_bytes(response.content)
        if hashlib.sha256(path.read_bytes()).hexdigest() != r.sha256:
            print("Check for changed response metadata or values in", r.file)


def viz(path):
    rows = []
    for s in path.read_text().splitlines():
        if s.startswith("#Table") and rows:
            break
        if s.strip() and not s.startswith("#"):
            rows.append(s)
    if not rows:
        return pd.DataFrame()
    t = pd.read_csv(
        io.StringIO("\n".join(rows[:1] + rows[3:])), sep="\t", skipinitialspace=True
    )
    for k in t.select_dtypes(include=["object", "string"]).columns:
        t[k] = t[k].str.strip()
    return t


def delta(ra, dec, x, y):
    return (ra - x) * 3600 * np.cos(np.deg2rad(y)), (dec - y) * 3600


def separation(ra, dec, x, y):
    return np.hypot(*delta(ra, dec, x, y))


def releases(cache, gaia):
    fit = pd.read_csv(ROOT.parent / "transit_fit.csv", index_col="parameter").value
    period = fit.period_d
    epoch = fit.epoch_bkjd
    rows = []
    for rel in ("q1_q12", "q1_q16", "q1_q17_dr24", "q1_q17_dr25"):
        for typ in ("koi", "tce"):
            table = rel + "_" + typ
            data = pd.read_csv(cache / table)
            if data.empty:
                continue
            assert len(data) == 1 and int(data.kepid.iloc[0]) == 2437897
            r = data.iloc[0]

            def val(key):
                return r[typ + "_" + key]

            p = val("period")
            ratio = round(period / p)
            E, N = val("dikco_mra"), val("dikco_mdec")
            D = val("time0bk")
            # KIC-referenced difference image offsets are in sky arcseconds.
            ra = r.ra + E / (3600 * np.cos(np.deg2rad(r.dec)))
            dec = r.dec + N / 3600
            e, n = delta(ra, dec, gaia.RA_ICRS, gaia.DE_ICRS)
            rows.append(
                dict(
                    table=table,
                    kic=2437897,
                    period=p,
                    epoch_bkjd=D,
                    factor=ratio,
                    delta_P_seconds=(ratio * p - period) * 86400,
                    delta_epoch_minutes=(D - epoch) * 1440,
                    depth_ppm=val("depth"),
                    duration_h=val("duration"),
                    ra=r.ra,
                    dec=r.dec,
                    east=E,
                    north=N,
                    east_err=val("dikco_mra_err"),
                    north_err=val("dikco_mdec_err"),
                    source_ra=ra,
                    source_dec=dec,
                    offset_e_gaia=e,
                    offset_n_gaia=n,
                    gaia_sep=np.hypot(e, n),
                    disposition=r.get("koi_disposition"),
                    comment=r.get("koi_comment"),
                )
            )
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "releases.csv", index=False, float_format="%.10g")
    print(
        out[
            [
                "table",
                "period",
                "epoch_bkjd",
                "delta_P_seconds",
                "delta_epoch_minutes",
                "gaia_sep",
            ]
        ].to_string(index=False)
    )
    return out.iloc[-1]


def field(cache, gaia, tce):
    h = pd.read_csv(cache / "hst")
    h["sep_gaia"] = separation(h.MatchRA, h.MatchDec, gaia.RA_ICRS, gaia.DE_ICRS)
    h["sep_tce"] = separation(h.MatchRA, h.MatchDec, tce.source_ra, tce.source_dec)
    detections = pd.read_csv(cache / "hstd")
    kept = h[h.sep_gaia < 1.25][
        ["MatchID", "MatchRA", "MatchDec", "sep_gaia", "sep_tce"]
    ]
    d = kept.merge(
        detections[
            [
                "MatchID",
                "ImageName",
                "Filter",
                "StartMJD",
                "StopMJD",
                "FluxAper2",
                "MagAper2",
                "MagAuto",
                "Flags",
            ]
        ],
        how="left",
        on="MatchID",
    )
    d.sort_values("sep_gaia").to_csv(
        ROOT / "hubble.csv", index=False, float_format="%.10g"
    )
    print(kept.sort_values("sep_gaia").to_string(index=False))


def context(cache, gaia):
    rows = []
    base = cache.resolve().parent
    # Parent cache holds complete tables. Use native period and coordinate fields.
    for name, table, idfield, pfield, ra, dec in [
        (
            "KOI",
            pd.read_csv(
                base / "koi.csv", usecols=["kepoi_name", "ra", "dec", "koi_period"]
            ),
            "kepoi_name",
            "koi_period",
            "ra",
            "dec",
        ),
        (
            "TCE",
            pd.read_csv(base / "tce.csv", usecols=["kepid", "ra", "dec", "tce_period"]),
            "kepid",
            "tce_period",
            "ra",
            "dec",
        ),
        ("TOI", pd.read_csv(base / "toi.csv"), "toi", "pl_orbper", "ra", "dec"),
        (
            "PS local",
            pd.read_csv(cache / "planet"),
            "pl_name",
            "pl_orbper",
            "ra",
            "dec",
        ),
        ("EB", viz(base / "check1"), "KIC", "Per", "_RA", "_DE"),
        ("VSX", viz(base / "6791vsx"), "Name", "Period", "RAJ2000", "DEJ2000"),
        (
            "de Marchi",
            viz(base / "priority" / "suba"),
            "Name",
            "Period",
            "RAJ2000",
            "DEJ2000",
        ),
        ("Mochejska 2002", viz(cache / "mo"), "ID", "Per", "RAJ2000", "DEJ2000"),
    ]:
        s = separation(table[ra], table[dec], gaia.RA_ICRS, gaia.DE_ICRS)
        k = s.idxmin()
        rows.append(
            dict(
                catalog=name,
                rows=len(table),
                within_10=int((s < 10).sum()),
                nearest=table[idfield].loc[k],
                arcsec=s[k],
                ra=table[ra].loc[k],
                dec=table[dec].loc[k],
                period=table[pfield].loc[k],
            )
        )
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "neighbors.csv", index=False, float_format="%.9g")
    print(out.to_string(index=False))


def check(cache):
    g = viz(cache / "gdr3")
    gaia = g[g.Source == SID].iloc[0]
    assert int(viz(cache / "kic").iloc[0].KIC) == 2437884
    target = json.loads((cache / "exofop").read_text())
    assert (
        not target["tois"] and not target["ctois"] and not target["planet_parameters"]
    )
    assert pd.read_csv(cache / "survey").empty
    assert len(viz(cache / "hunt")) == 1
    assert viz(cache / "mo5").iloc[0].ID == "V31"
    tce = releases(cache, gaia)
    assert tce.gaia_sep < 0.15
    field(cache, gaia, tce)
    context(cache, gaia)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache", type=Path)
    ap.add_argument("--fetch", action="store_true")
    a = ap.parse_args()
    if a.fetch:
        get(a.cache)
    check(a.cache)
