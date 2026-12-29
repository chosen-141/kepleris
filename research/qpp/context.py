"""Review TIC fields and previously reported variability for the most impulsive examples."""

from series import C
import json, hashlib, argparse, requests
import pandas as pd
from pathlib import Path
import concurrent.futures
import time

TICS = [206556679, 67649023, 117880865, 160329609, 124494465, 246897668]


def requests_for():
    A = pd.read_csv(C / "cohort.csv").set_index("tic")
    for key, coords in [
        ("vva", "19.341167 -57.0889149"),
        ("vvb", "18.65276 -34.580824"),
    ]:
        yield (
            key,
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            {
                "-source": "I/355/gaiadr3",
                "-c": coords,
                "-c.rs": 53,
                "-out": "Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Plx,e_Plx,Gmag,BP-RP,RUWE",
                "-out.max": 40,
            },
        )
    yield (
        "paper1",
        "https://api.openalex.org/works",
        {
            "search": "TESS white light quasi periodic pulsations 20 second cadence flare M dwarf",
            "per_page": 8,
        },
    )
    for idx, term in enumerate(
        [
            '"TIC 206556679" flare',
            "206556679",
            "2MASS J01172190-5705199",
            "long duration flare rotational modulation TESS M dwarfs",
        ]
    ):
        yield (
            "oa" + str(idx),
            "https://api.openalex.org/works",
            {"search": term, "per_page": 10},
        )
    yield (
        "exofop",
        "https://exofop.ipac.caltech.edu/tess/target.php",
        {"id": 206556679, "json": ""},
    )
    yield (
        "simbad",
        "https://simbad.cds.unistra.fr/simbad/sim-id",
        {"Ident": "2MASS J01172190-5705199", "output.format": "ASCII"},
    )
    for tic in TICS:
        r = A.loc[tic]
        query = dict(
            service="Mast.Catalogs.Tic.Cone",
            params=dict(ra=r.ra, dec=r.dec, radius=0.03),
            pagesize=500,
            format="json",
        )
        yield (
            f"tic{tic}",
            "https://mast.stsci.edu/api/v0/invoke",
            {"request": json.dumps(query)},
        )
        yield (
            f"vsx{tic}",
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            {
                "-source": "B/vsx/vsx,I/358/vclassre",
                "-c": f"{r.ra:.7f} {r.dec:.7f}",
                "-c.rs": 45,
                "-out.max": 100,
            },
        )
        yield (
            f"lit{tic}",
            "https://api.openalex.org/works",
            {"search": f'"TIC {tic}"', "per_page": 6},
        )


def fetch(cache, offline=False):
    def get(item):
        key, url, data = item
        f = cache / key
        params = requests.Request("GET", url, params=data).prepare().url
        if not f.exists():
            if offline:
                return
            try:
                r = requests.get(url, params=data, timeout=35)
                print(key, r.status_code, len(r.content), flush=True)
                if not r.ok:
                    return
                if key.startswith(("tic", "lit")):
                    r.json()
                f.write_bytes(r.content)
            except Exception as e:
                print(e, flush=True)
                return
            time.sleep(0.5)
        return [key, hashlib.sha256(f.read_bytes()).hexdigest(), params]

    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        rows = list(pool.map(get, requests_for()))
    pd.DataFrame([z for z in rows if z], columns=["key", "sha256", "url"]).to_csv(
        cache / "queries.csv", index=False
    )


def parse(cache):
    sources = []
    for key in ("vva", "vvb"):
        if (cache / key).exists():
            a = pd.read_csv(cache / key, sep="\t", comment="#", dtype=str).iloc[2:]
            sources.append(a.map(lambda x: x.strip() if isinstance(x, str) else x))
    if sources:
        pd.concat(sources).to_csv(cache / "field.csv", index=False)
    fields = []
    for tic in TICS:
        for tag in ["tic", "vsx", "lit"]:
            f = cache / (tag + str(tic))
            if not f.exists():
                continue
            if tag == "tic":
                j = json.loads(f.read_text())
                print(tic, j.get("status"))
                if j.get("status") != "COMPLETE":
                    continue
                A = pd.DataFrame(j["data"])[
                    ["ID", "ra", "dec", "pmRA", "pmDEC", "plx", "Tmag"]
                ]
                A.insert(0, "centre", tic)
                fields.append(A)
            if tag == "vsx":
                print(
                    tic,
                    [
                        s[:185]
                        for s in f.read_text().splitlines()
                        if s and not s.startswith("#")
                    ][:11],
                )
            if tag == "lit":
                j = json.loads(f.read_text())
                print(tic, j["meta"]["count"], [i["title"][:90] for i in j["results"]])
    if fields:
        pd.concat(fields).to_csv(
            cache / "fields.csv", index=False, float_format="%.11g"
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("cache", type=Path)
    p.add_argument("--offline", action="store_true")
    p.add_argument("--pixel", action="store_true")
    args = p.parse_args()
    if args.pixel and not args.offline:
        from fast import download, url

        n = "tess2026137223500-s0104-0000000206556679-0306-s_tp.fits"
        print(download(args.cache, n, url(n)))
    fetch(args.cache, args.offline)
    parse(args.cache)
