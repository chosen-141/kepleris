"""Match frozen Q1 directions to published NGC 6819 tables."""

import argparse
from urllib.parse import urlencode
import re
from html.parser import HTMLParser
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
URLS = {
    "gaiaextra": "https://gea.esac.esa.int/tap-server/tap/sync?"
    + urlencode(
        dict(
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            MAXREC=10000,
            QUERY=(
                "SELECT source_id,ra,dec,phot_g_mean_mag FROM gaiadr3.gaia_source "
                "WHERE source_id IN (2076488942409044864,2076581988577868032,"
                "2076487739818146048,2076581748057139456)"
            ),
        )
    ),
    "blue.mrt": "https://content.cld.iop.org/journals/1538-3881/165/5/188/revision3/ajacc0f0t5_mrt.txt",
    "arxiv.html": "https://arxiv.org/html/2405.03887v1",
    "mrt": "https://content.cld.iop.org/journals/1538-3881/172/3/137/revision1/ajae877et1_mrt.txt",
    "rotation.csv": "https://zenodo.org/records/23431597/files/final_catalog_NGC6819.csv",
    "kic15": (
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=V/133/kic"
        "&-c=295.25%20%2B40.21&-c.rm=15&-out=KIC,RAJ2000,DEJ2000&-out.max=50000"
    ),
}


class Parse(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rows = []
        self.content = None

    def handle_starttag(self, tag, attrs):
        if tag == "tr":
            self.table = int(re.search(r"\.T(\d+)\.", dict(attrs)["id"])[1])
            self.row = []
        if tag in ("td", "th"):
            self.content = []

    def handle_data(self, data):
        if self.content is not None:
            self.content.append(data)

    def handle_endtag(self, tag):
        if tag in ("td", "th"):
            self.row.append("".join(self.content).strip())
            self.content = None
        if tag == "tr":
            self.rows.append((self.table, self.row))


def sex(value):
    h, m, s = map(float, value.split())
    return h + m / 60 + s / 3600


def sanjayan(file):
    parser = Parse()
    parser.feed(file.read_text())
    kind = {
        3: "rotation",
        4: "unclassified",
        7: "rotation",
        8: "rotation",
        9: "unclassified",
    }
    rows = []
    for tab, row in parser.rows:
        if len(row) == 1:
            kind[tab] = re.sub(r"\\[a-z]+", "", row[0]).replace("\u2009", " ")
        elif tab == 10 and row[0].startswith("19 "):
            rows.append(
                dict(
                    source="S24",
                    table=10,
                    ra=15 * sex(row[0]),
                    dec=sex(row[1]),
                    period=float(row[2]),
                    kind=row[3],
                    origin="paper_position",
                )
            )
        elif re.fullmatch(r"\d{19}", row[0]):
            kic = (row[1].split() or [""])[0]
            # In tables 2 and 6 column 3 is G, not a period.
            val = re.match(r"\d+\.\d+", row[2]) if tab not in (2, 6) else None
            rows.append(
                dict(
                    source="S24",
                    table=tab,
                    gaia=row[0],
                    kind=kind[tab],
                    kic=kic if kic.isdigit() else "",
                    period=float(val[0]) if val else np.nan,
                )
            )
    return rows


def soares(file):
    rows = []
    for line in file.read_text().splitlines():
        if re.match(r"^ *\d+ 207\d{16} ", line):
            rows.append(
                dict(
                    source="SF26",
                    table=1,
                    gaia=line[3:22],
                    kic=line[30:37].strip(),
                    ra=float(line[38:50]),
                    dec=float(line[51:62]),
                    kind=line[76:78].strip(),
                    period=float(line[79:84]),
                    err_d=float(line[85:89]),
                    flag="blend=" + line[118],
                    origin="paper_position",
                )
            )
    return rows


def sagyn(file):
    # GaiaDR3 is in floating-point scientific notation. Use the intact KIC instead.
    rows = []
    for r in pd.read_csv(file).itertuples():
        rows.append(
            dict(
                source="SG",
                table=1,
                kic=str(r.KIC_ID),
                kind="rotation",
                period=r.gp_period_median,
                err_d=max(r.gp_period_lower, r.gp_period_upper),
                flag=r.contam,
            )
        )
    return rows


def guzik(file):
    modes = {}
    for line in file.read_text().splitlines():
        if re.match(r"^\d{7} ", line):
            modes.setdefault(line[:7], []).append(
                (line[8:13].strip(), float(line[14:25]))
            )
    assert sum(map(len, modes.values())) == 512
    return modes


def dist(ra, dec, a, d):
    rad = np.pi / 180
    h = (
        np.sin(rad * (dec - d) / 2) ** 2
        + np.cos(rad * d) * np.cos(rad * dec) * np.sin(rad * (ra - a) / 2) ** 2
    )
    return 7200 * np.arcsin(np.sqrt(h)) / rad


def catalog(cache, gaia):
    for name, url in URLS.items():
        path = cache / name
        if not path.exists():
            resp = requests.get(url, timeout=75)
            resp.raise_for_status()
            path.write_bytes(resp.content)
    k = pd.read_csv(cache / "kic15", sep="\t", dtype=str, comment="#").iloc[2:]
    k.index = k.KIC.str.strip()
    rows = (
        sanjayan(cache / "arxiv.html")
        + soares(cache / "mrt")
        + sagyn(cache / "rotation.csv")
    )
    modes = guzik(cache / "blue.mrt")
    for kic in modes:
        rows.append(
            dict(source="G23", table=5, kic=kic, kind="frequency", period=np.nan)
        )
    extra = pd.read_csv(cache / "gaiaextra", dtype={"source_id": str}).set_index(
        "source_id"
    )
    gaia = pd.concat([gaia, extra[~extra.index.isin(gaia.index)]])
    for row in rows:
        if "ra" in row:
            continue
        if row.get("gaia") in gaia.index:
            g = gaia.loc[row["gaia"]]
            row.update(ra=g.ra, dec=g.dec, origin="Gaia_DR3")
        elif row.get("kic") in k.index:
            star = k.loc[row["kic"]]
            row.update(ra=float(star.RAJ2000), dec=float(star.DEJ2000), origin="KIC")
    df = pd.DataFrame(rows)
    print(
        df.groupby(["source", "table"]).agg(
            rows=("source", "size"),
            located=("ra", "count"),
            periods=("period", "count"),
        )
    )
    assert df.groupby("source").size().to_dict() == {
        "S24": 385,
        "SF26": 87,
        "SG": 152,
        "G23": 5,
    }
    assert not df[["ra", "dec"]].isna().any().any()
    return df, modes


def match(frozen, cat, gaia, modes):
    rows = []
    for r in frozen.itertuples():
        gdist = dist(gaia.ra, gaia.dec, r.ra, r.dec)
        idx = gdist.idxmin()
        nearby = cat.assign(arcsec=dist(cat.ra, cat.dec, r.ra, r.dec))
        for src, v in nearby.groupby("source"):
            v = v.sort_values("arcsec")
            for i, star in enumerate(v.itertuples()):
                if i > 0 and star.arcsec > 8:
                    break
                multiple = df = np.nan
                period = star.period
                flag = star.flag
                if src == "G23":
                    flag, freq = min(
                        modes[star.kic], key=lambda mode: abs(mode[1] - r.f)
                    )
                    period, multiple, df = 1 / freq, 1.0, r.f - freq
                elif np.isfinite(period) and period > 0:
                    multiple = min(
                        [0.5, 1, 2, 3, 4], key=lambda n: abs(n - r.f * period)
                    )
                    df = r.f - multiple / period
                rows.append(
                    dict(
                        label=r.label,
                        ra=r.ra,
                        dec=r.dec,
                        f=r.f,
                        gaia_nearest=idx,
                        G=gaia.at[idx, "phot_g_mean_mag"],
                        nearest_arcsec=gdist[idx],
                        source=src,
                        table=star.table,
                        kind=star.kind,
                        paper_gaia=star.gaia,
                        kic=star.kic,
                        position=star.origin,
                        paper_ra=star.ra,
                        paper_dec=star.dec,
                        sky_distance=star.arcsec,
                        P_paper=period,
                        err_d=star.err_d,
                        cycles_per_P=r.f * period,
                        harmonic=multiple,
                        expected_cpd=multiple / period,
                        df_cpd=df,
                        close=star.arcsec <= 3,
                        consistent=abs(df) <= 1 / 33.5,
                        flag=flag,
                    )
                )
    return pd.DataFrame(rows)


def run(cache, stamps):
    cache.mkdir(parents=True, exist_ok=True)
    g = pd.read_csv(stamps / "6819gaia", dtype={"source_id": str}).set_index(
        "source_id"
    )
    s = pd.read_csv(stamps / "6819freeze.csv")
    assert len(s) == 30
    cat, modes = catalog(cache, g)
    data = match(s, cat, g, modes)
    data.to_csv(ROOT / "matches.csv", index=False, float_format="%.11g")
    for code, sub in list(data.groupby("source")) + [("all", data)]:
        for radius in (3.0, 4.0, 8.0):
            v = sub[sub.sky_distance <= radius]
            print(code, radius, v.label.nunique(), v[v.consistent].label.nunique())
    possible = data[(data.sky_distance <= 4) & data.consistent].copy()
    possible["order"] = possible.source.map(dict(S24=0, G23=1, SF26=2, SG=3))
    best = possible.sort_values(["label", "order", "sky_distance"]).drop_duplicates(
        "label"
    )
    assert len(best) == 30
    assert best.close.sum() == 29 and best.harmonic.value_counts().to_dict() == {
        1: 13,
        2: 15,
        4: 2,
    }
    print(
        "Matches with absolute frequency difference <= 0.01 c/d:",
        (abs(best.df_cpd) <= 0.01).sum(),
    )
    best.drop(columns=["order"]).to_csv(
        ROOT / "summary.csv", index=False, float_format="%.11g"
    )
    print(best.groupby(["source", "harmonic"]).size())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=Path, default=Path("cache/literature6819"))
    parser.add_argument("--stamps", type=Path, default=Path("cache"))
    args = parser.parse_args()
    run(args.cache, args.stamps)
