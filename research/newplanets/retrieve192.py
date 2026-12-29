"""Retrieve short-cadence Kepler and independent TESS coverage."""

import gzip
import hashlib
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

import pandas as pd
import requests

from acquire import BASE, HERE


def get(job):
    p, url = job
    try:
        if not p.exists():
            r = requests.get(url, timeout=45)
            r.raise_for_status()
            data = r.content
            if p.name.endswith(".fits"):
                assert data.startswith(b"SIMPLE") and len(data) % 2880 == 0
            if p.name.endswith(".gz"):
                assert data.startswith(b"\x1f\x8b")
            p.write_bytes(data)
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        print(p.name, p.stat().st_size, flush=True)
    except (AssertionError, OSError, requests.RequestException) as ex:
        print(p.name, str(ex)[:70], flush=True)
        h = "failed"
    return [p.name, url, h]


def run(root):
    urls = {}
    urls["mast192"] = "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync?" + urlencode(
        {
            "request": "doQuery",
            "lang": "ADQL",
            "format": "csv",
            "query": "SELECT TOP 250 obs_id,access_url FROM ivoa.obscore WHERE target_name='158626833' AND obs_collection='TESS'",
        }
    )
    with gzip.open(root / "manifest.gz", "rt") as f:
        for line in f:
            if "/009146018/" in line and line.endswith("_slc.fits\n"):
                p = line.strip()[2:]
                urls[Path(p).name] = BASE + p
    results = []
    with ThreadPoolExecutor(3) as pool:
        for i in range(0, len(urls), 6):
            sub = list(urls.items())[i : i + 6]
            rows = list(pool.map(get, [(root / k, u) for k, u in sub]))
            results.extend(rows)
            if all(r[-1] == "failed" for r in rows) and not any(
                (root / k).exists() for k in urls
            ):
                print("Archive interruption", flush=True)
                break
        if (root / "mast192").exists():
            t = pd.read_csv(root / "mast192")
            jobs = [
                (root / Path(url).name, url)
                for url in t.access_url
                if str(url).startswith("https://mast.stsci.edu/")
                and url.endswith("_lc.fits")
            ]
            results.extend(pool.map(get, jobs))
    pd.DataFrame(results, columns=["file", "url", "sha256"]).to_csv(
        HERE / "followup.csv", index=False
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
