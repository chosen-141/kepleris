"""Public photometry and follow-up catalogs."""

import csv
import gzip
import hashlib
import os
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

import pandas as pd
import requests

D = Path(os.getenv("ORBITS", os.getenv("D", "raw")))
D.mkdir(exist_ok=True)
O = Path(os.getenv("DYNAMICS", os.getenv("O", "prior")))
ROOT = Path(__file__).resolve().parent
K = 11013201
K2 = 10482160
BASE = "https://stpubdata.s3.amazonaws.com/kepler/public/"


def fetch(pair):
    key, url = pair
    if (D / key).exists():
        return True
    try:
        r = requests.get(url, timeout=28)
        print(key, r.status_code, len(r.content), r.content[:16], flush=True)
        if r.ok and (
            not key.endswith(".fits")
            or (r.content.startswith(b"SIMPLE") and len(r.content) % 2880 == 0)
        ):
            (D / key).write_bytes(r.content)
            return True
    except (OSError, requests.RequestException) as e:
        print(str(e)[:50])
    return False


def acquire(u):
    with ThreadPoolExecutor(max_workers=3) as pool:
        for pause in (0, 12, 30):
            m = [z for z in u.items() if not (D / z[0]).exists()]
            if not m:
                break
            time.sleep(pause)
            list(pool.map(fetch, m))


def plan():
    u = {}
    with gzip.open(O / "manifest.gz", "rt") as h:
        for line in h:
            if not ("011013201" in line or "010482160" in line):
                continue
            if not line.strip().endswith(("_llc.fits", "_slc.fits")):
                continue
            if "011013201" in line and "llc" in line:
                continue
            u[Path(line.strip()).name] = BASE + line.strip()[2:]
    for r in pd.read_csv(ROOT.parent / "dynamics" / "literature.csv").itertuples():
        if r.bytes == 0:
            u[r.file] = r.url
    for i, q in enumerate(
        ['"Kepler-1739"', '"KOI-1170"', '"KOI-972" AND "pulsation"', '"10482160"']
    ):
        u[f"q{i}"] = "https://api.openalex.org/works?" + urlencode(
            {
                "search": q,
                "per-page": 25,
                "select": "doi,title,publication_year,ids,open_access",
            }
        )
    return u


def record(u, fn):
    with open(fn, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["file", "url", "bytes", "sha256"])
        for k, v in u.items():
            p = D / k
            w.writerow(
                [
                    k,
                    v,
                    p.stat().st_size if p.exists() else 0,
                    hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else "",
                ]
            )


if __name__ == "__main__":
    u = plan()
    acquire(u)
    record(u, "sources.csv")
