"""Timing, planetary systems and false-positive context for the held-out-period survey."""

import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

import pandas as pd

from acquire import HERE, fetch

VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"


def tap(q):
    return "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "format": "csv", "query": q}
    )


urls = {
    "times": VIZ
    + urlencode({"-source": "J/ApJS/225/9/table3", "-out.max": "unlimited"}),
    "summary": VIZ
    + urlencode({"-source": "J/ApJS/225/9/table4", "-out.max": "unlimited"}),
    "ps": tap(
        "select pl_name,hostname,ra,dec,pl_orbper,pl_tranmid,pl_rade,discoverymethod,disc_year,st_rad,st_mass,tic_id,gaia_dr3_id from pscomppars"
    ),
    "variables": VIZ + urlencode({"-source": "J/AJ/151/68", "-out.max": 5000}),
    "toi": tap("select toi,tid,ra,dec,pl_orbper,tfopwg_disp from toi"),
}
if __name__ == "__main__":
    root = Path(sys.argv[1])
    with ThreadPoolExecutor(3) as ex:
        jobs = [(root / name, url) for name, url in urls.items()]
        out = []
        for (p, url), sha in zip(jobs, ex.map(fetch, jobs)):
            out.append([p.name, url, sha])
            print(p.name, sha, p.stat().st_size if p.exists() else 0, flush=True)
        pd.DataFrame(out, columns=["file", "url", "sha256"]).to_csv(
            HERE / "references.csv", index=False
        )
