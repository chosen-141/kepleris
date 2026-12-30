"""Metadata, archival tables and literature checks for the timing study."""

import hashlib
import os
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

import pandas as pd
import requests

D = Path(os.environ.get("DYNAMICS", os.environ.get("D", "cache")))
D.mkdir(exist_ok=True, parents=True)
ROOT = Path(__file__).resolve().parent


def urls():
    path = {}
    for tab in ["catalogs", "references"]:
        for r in pd.read_csv(ROOT.parent / "newplanets" / (tab + ".csv")).itertuples():
            if r.file in ["koi.csv", "times", "summary", "ps"]:
                path[r.file] = r.url
    for k, z in [
        ["rowe2", "J/ApJS/217/16/table2"],
        ["h17m", "J/AJ/154/5/table1"],
        ["h17z", "J/AJ/154/5/table2"],
        ["mcrot", "J/ApJS/211/24/table1"],
        ["ofir1", "J/ApJS/234/9/table1"],
        ["htt", "J/ApJS/225/9/table2"],
    ]:
        path[k] = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode(
            {"-source": z, "-out.max": "unlimited"}
        )
    path["masses"] = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urlencode(
        {
            "query": "select pl_name,hostname,ra,dec,pl_orbper,pl_tranmid,pl_bmasse,pl_bmasseerr1,pl_bmasseerr2,pl_bmasselim,pl_bmassprov,pl_rade,st_mass,pl_refname,ttv_flag,default_flag from ps where hostname like 'Kepler-%'",
            "format": "csv",
        }
    )
    return path


def read(k):
    return (
        pd.read_csv(D / k, sep="\t", comment="#", dtype=str, low_memory=False)
        .iloc[2:]
        .reset_index(drop=True)
    )


def download(it):
    k, u = it
    p = D / k
    if p.exists():
        return True
    try:
        r = requests.get(u, timeout=130)
        print(k, r.status_code, len(r.content), flush=True)
        if r.ok and (("asu-tsv" not in u) or b"#Table" in r.content):
            p.write_bytes(r.content)
            return True
    except (OSError, requests.RequestException) as e:
        print(k, str(e)[:65], flush=True)
    return False


def receipts(us, where):
    rows = []
    for k, u in us.items():
        fn = D / k
        rows.append(
            [
                k,
                u,
                fn.stat().st_size if fn.exists() else 0,
                hashlib.sha256(fn.read_bytes()).hexdigest() if fn.exists() else None,
            ]
        )
    df = pd.DataFrame(rows, columns=["file", "url", "bytes", "sha256"])
    if Path(where).exists():
        old = pd.read_csv(where)
        if set(old.sha256) != set(df.sha256):
            df.to_csv(D / where, index=False)
            print("Live inputs changed. See new receipts in cache.")
            return
    df.to_csv(where, index=False)


def retrieve(us):
    for i in range(4):
        missing = [x for x in us.items() if not (D / x[0]).is_file()]
        if not missing:
            break
        if i:
            time.sleep(22 * i)
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(download, missing))


if __name__ == "__main__":
    us = urls()
    retrieve(us)
    receipts(us, "sources.csv")
