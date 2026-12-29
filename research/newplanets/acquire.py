"""Complete the original 165-system sample. No raw inputs added to the repository."""

import datetime
import gzip
import hashlib
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
BASE = "https://stpubdata.s3.amazonaws.com/kepler/public/"
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?format=csv&query="
SOURCES = {
    "koi.csv": TAP + "select+*+from+cumulative",
    "tce.csv": TAP + "select+*+from+q1_q17_dr25_tce",
    "manifest.gz": BASE + "manifest.txt.gz",
    "stellar": json.loads((HERE.parent / "catalog_metrics.json").read_text())[
        "sources"
    ][0]["url"],
}


def fetch(job):
    path, url = job
    for i in range(3):
        try:
            if not path.exists():
                r = requests.get(url, timeout=35)
                r.raise_for_status()
                b = r.content
                if path.suffix == ".fits":
                    assert b.startswith(b"SIMPLE") and len(b) % 2880 == 0
                path.write_bytes(b)
            return hashlib.sha256(path.read_bytes()).hexdigest()
        except (AssertionError, OSError, requests.RequestException) as e:
            print(str(e)[:80], flush=True)
            time.sleep(2**i)
    return "failed"


def setup(root):
    jobs = []
    for key, val in SOURCES.items():
        relative = root.parent / ("full" if key.endswith(".csv") else "catalog") / key
        if not (root / key).exists() and relative.exists():
            (root / key).write_bytes(relative.read_bytes())
        jobs.append((root / key, val))
    src = pd.DataFrame(
        [[path.name, url, fetch((path, url))] for path, url in jobs],
        columns=["file", "url", "sha256"],
    )
    assert "failed" not in src.sha256.values
    src.to_csv(HERE / "catalogs.csv", index=False)
    s = pd.read_csv(root / "stellar")
    d = pd.read_csv(root / "koi.csv", low_memory=False)
    g = (
        d[~d.koi_disposition.eq("FALSE POSITIVE")]
        .groupby("kepid")
        .agg(n=("kepid", "size"), r=("koi_prad", "max"), p=("koi_period", "min"))
    )
    f = (
        s.merge(g, on="kepid")
        .query("n>=3 & r<8 & dutycycle>0.78 & dataspan>1350 & logg>4 & p>0.7")
        .sort_values("rrmscdpp03p0")
    )
    previous = set(
        pd.read_csv(HERE.parent / "full/systems.csv").file.str[4:13].astype(int)
    )
    f = f[~f.kepid.isin(previous)]
    cohort = HERE / "cohort.csv"
    if not cohort.exists():
        f[
            [
                "kepid",
                "n",
                "r",
                "p",
                "ra",
                "dec",
                "teff",
                "logg",
                "kepmag",
                "rrmscdpp03p0",
            ]
        ].to_csv(cohort, index=False)
    keys = list(pd.read_csv(cohort).kepid)
    print("Cohort", len(keys), flush=True)
    plan = {k: [] for k in keys}
    with gzip.open(root / "manifest.gz", "rt") as stream:
        for line in stream:
            if line.endswith("_llc.fits\n"):
                path = line.strip()[2:]
                if path.startswith("lightcurves/") and path.split("/")[2].isdigit():
                    k = int(path.split("/")[2])
                    if k in plan:
                        plan[k].append(path)
    print("Total planned", sum(len(a) for a in plan.values()), flush=True)
    return plan


def recover(root):
    tables = []
    with ThreadPoolExecutor(4) as pool:
        for k, files in setup(root).items():
            files = sorted(set(files))
            jobs = [(root / Path(p).name, BASE + p) for p in files]
            # Back off on temporary archive failures before opening the next group.
            if any(not f.exists() for f, _ in jobs):
                test = next(j for j in jobs if not j[0].exists())
                for delay in [15, 30, 45, 60, 60, 60]:
                    if fetch(test) != "failed":
                        break
                    print("Archive retry after", delay, "s", flush=True)
                    time.sleep(delay)
                else:
                    print("Incomplete data at KIC", k, flush=True)
                    break
            hashes = list(pool.map(fetch, jobs))
            rows = pd.DataFrame({"file": [p.name for p, u in jobs], "sha256": hashes})
            rows.to_csv(root / f"{k}.receipt", index=False)
            tables.append(rows)
            print(
                k,
                len(files),
                sum(h != "failed" for h in hashes),
                datetime.datetime.now(datetime.UTC),
                flush=True,
            )
    products = pd.concat(tables, ignore_index=True)
    for k in range(0, len(products), 750):
        products.iloc[k : k + 750].to_csv(HERE / f"products{k // 750}.csv", index=False)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    root.mkdir(exist_ok=True, parents=True)
    recover(root)
