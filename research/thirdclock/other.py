"""Additional data sources and checks on the KIC 11455484 field."""

import hashlib
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

import pandas as pd
import requests

from fetch import HERE, SRC


def sources():
    V = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
    Z = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?"
    G = "https://gea.esac.esa.int/tap-server/tap/sync?"
    O = "https://api.openalex.org/works?"
    ra, dec = 292.028190301511, 49.387384619429305
    model = f"select * from gaiadr3.vari_eclipsing_binary where source_id={SRC}"
    gref = f"SELECT * FROM gaiadr3.gaia_source WHERE source_id={SRC}"
    urls = {
        "ztf": Z
        + urlencode({"POS": f"CIRCLE {ra:.7f} {dec:.7f} 0.001", "FORMAT": "csv"}),
        "model": G
        + urlencode(
            {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": model}
        ),
        "vsx": V
        + urlencode(
            {"-source": "B/vsx/vsx", "-c": f"{ra} +{dec}", "-c.rs": 25, "-out.max": 100}
        ),
        "gref": G
        + urlencode(
            {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": gref}
        ),
        "ebr": "https://keplerebs.villanova.edu/data/download_data.php?kic=11455484&extension=raw",
    }
    for table, name in [
        ("I/358/veb", "gecl"),
        ("II/246/out", "twomass"),
        ("V/133/kic", "kic"),
        ("IV/39/tic82", "tic"),
        ("II/349/ps1", "pan"),
    ]:
        urls[name] = V + urlencode(
            {
                "-source": table,
                "-c": f"{ra:.7f} +{dec:.7f}",
                "-c.rs": 15,
                "-out.max": 100,
                "-out.all": "",
            }
        )
    for f in "rg":
        urls["ztf" + f] = Z + urlencode(
            {"POS": f"CIRCLE {ra:.6f} {dec:.6f} 0.0006", "FORMAT": "csv", "BANDNAME": f}
        )
    for i, query in enumerate(
        ['"KIC 11455484"', '"KOI-3673"', '"2129761101110003200"']
    ):
        urls[f"ref{i}"] = O + urlencode(
            dict(
                search=query, **{"per-page": 30, "select": "doi,title,publication_year"}
            )
        )
    return urls


def request(z):
    root, name, url = z
    path = root / name
    alt = {"ztf": "ztf11455484", "model": f"model{SRC}", "vsx": f"vsx{SRC}"}
    if name in alt and (root.parent / "echoes" / alt[name]).exists():
        path.write_bytes((root.parent / "echoes" / alt[name]).read_bytes())
    if not path.exists():
        try:
            r = requests.get(url, timeout=20)
            print(name, r.status_code, len(r.content), r.content[:32], flush=True)
            if r.ok and (
                b"#Table" in r.content
                or r.content.startswith(
                    (
                        b"solution_",
                        b"oid,",
                        b'{"meta',
                        b'"oid"',
                        b"frequency",
                        b"  1",
                        b"1.",
                    )
                )
                or b"magerr" in r.content[:500]
            ):
                path.write_bytes(r.content)
        except requests.RequestException as e:
            print(str(e)[:99], flush=True)
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "failed"


def run(root):
    root.mkdir(parents=True, exist_ok=True)
    urls = sources()
    if "--published" in sys.argv:
        table = pd.read_csv(HERE / "other.csv")
        urls = {
            r.file: r.url
            for r in table.itertuples()
            if r.sha256 != "failed" and not r.file.startswith("ref")
        }
    for i in range(10 if "--watch" in sys.argv else 1):
        jobs = [(root, n, u) for n, u in urls.items()]
        with ThreadPoolExecutor(2) as pool:
            if i == 0:
                results = list(pool.map(request, jobs))
            else:
                wait = [j for j in jobs if not (root / j[1]).exists()]
                sample = (
                    [j for j in jobs if j[1] in ("ztf", "model")]
                    + [wait[(i + 3) % len(wait)]]
                    if wait
                    else []
                )
                if any(v != "failed" for v in pool.map(request, sample)):
                    results = list(pool.map(request, jobs))
        if "--published" not in sys.argv:
            pd.DataFrame(
                {"file": urls.keys(), "url": urls.values(), "sha256": results}
            ).to_csv(HERE / "other.csv", index=False)
        if "--watch" not in sys.argv:
            break
        time.sleep(47)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
