"""Coordinate cross-checks. Missing services return explicit status codes."""

import requests, concurrent.futures as cf, pandas as pd
from pathlib import Path
import os

root = Path(os.environ.get("OG", "cache"))


def run(a):
    k, host, query = a
    out = root / ("context88_" + k)
    if not out.exists():
        try:
            r = requests.get(
                host,
                params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query),
                timeout=30,
            )
            if not r.ok or "<html" in r.text[:200]:
                return [k, r.url, str(r.status_code), ""]
            out.write_bytes(r.content)
        except Exception as e:
            return [k, host, type(e).__name__, ""]
    s = out.read_text()
    return [k, host + " " + query, "response", s[:500]]


if __name__ == "__main__":
    C = "1=contains(point('ICRS',ra,dec),circle('ICRS',77.4156667,-68.9081944,0.003))"
    tic = (
        'SELECT TOP 5 TIC,RAJ2000,DEJ2000,Tmag,GAIA FROM "IV/39/tic82" WHERE '
        + C.replace("ra,dec", "RAJ2000,DEJ2000")
    )
    sim = "SELECT TOP 5 main_id,ra,dec,otype,nbref FROM basic WHERE " + C
    q = [
        ("TIC", "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync", tic),
        ("SIMBAD", "https://simbad.cds.unistra.fr/simbad/sim-tap/sync", sim),
        ("Harvard", "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", sim),
        (
            "NASA",
            "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
            "select pl_name,ra,dec from pscomppars where " + C,
        ),
        (
            "TIC_MAST",
            "https://mast.stsci.edu/vo-tap/api/v0.1/tic/sync",
            "select top 10 ID,ra,dec,Tmag from dbo.CatalogRecord where " + C,
        ),
    ]
    with cf.ThreadPoolExecutor(4) as p:
        rows = list(p.map(run, q))
    d = pd.DataFrame(rows, columns=["service", "request", "status", "excerpt"])
    print(d[["service", "status", "excerpt"]].to_string(index=False, max_colwidth=125))
    d.to_csv("context.csv", index=False)
