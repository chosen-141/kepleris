"""Retrieve additional long-cadence Kepler stars from the public MAST AWS manifest."""

import datetime
import gzip
import hashlib
import os
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(os.environ.get("LT", "cache"))
PRE = Path(os.environ.get("C", ROOT))
HERE = Path(__file__).parent.absolute()
FULL = PRE.parent / "full" if (PRE.parent / "full").exists() else PRE
BASE = "https://stpubdata.s3.amazonaws.com/kepler/public/"
ROOT.mkdir(exist_ok=True, parents=True)


def fetch(pair):
    f, url = pair
    if f.exists():
        return True
    try:
        r = requests.get(url, timeout=45)
        if r.ok and (
            f.suffix != ".fits"
            or r.content.startswith(b"SIMPLE")
            and len(r.content) % 2880 == 0
        ):
            f.write_bytes(r.content)
            return True
        print(f.name, r.status_code, str(r.content[:28]), flush=True)
    except Exception as e:
        print(f.name, str(e)[:65], flush=True)
    return False


def search(f):
    return next((d / f for d in [ROOT, PRE, FULL] if (d / f).is_file()), ROOT / f)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def targets():
    k = pd.read_csv(PRE / "koi.csv", low_memory=False)
    s = pd.read_csv(PRE / "stellar", low_memory=False)
    g = (
        k[k.koi_disposition != "FALSE POSITIVE"]
        .groupby("kepid")
        .agg(
            n=("kepid", "size"),
            r=("koi_prad", "max"),
            p=("koi_period", "min"),
            p1=("koi_period", "max"),
            rstar=("koi_srad", "median"),
            mstar=("koi_smass", "median"),
        )
    )
    f = (
        s.merge(g, on="kepid")
        .query("n>=2 and r<8 and dutycycle>0.78 and dataspan>1350 and logg>4 and p>0.7")
        .copy()
    )
    old = pd.concat(
        [
            pd.read_csv(HERE.parent / "full/systems.csv"),
            *[pd.read_csv(HERE.parent / f"newplanets/products{n}.csv") for n in [0, 1]],
        ]
    )
    f["prior"] = f.kepid.isin(old.file.str[4:13].astype(int))
    # Relative area and noise for long-period searches, boosted for known multis.
    f["cost"] = f.rrmscdpp12p0 * f.rstar**2 / np.sqrt(f.n - 1)
    f = f.sort_values(["prior", "cost"], ascending=[False, True])
    return f[
        [
            "kepid",
            "prior",
            "n",
            "r",
            "p",
            "p1",
            "rstar",
            "mstar",
            "teff",
            "logg",
            "ra",
            "dec",
            "kepmag",
            "rrmscdpp12p0",
            "cost",
        ]
    ]


def plan(ids):
    a = {k: [] for k in ids}
    with gzip.open(PRE / "manifest.gz", "rt") as h:
        for s in h:
            if s.startswith("./lightcurves/") and s.endswith("_llc.fits\n"):
                n = s.strip()[2:]
                k = int(n.split("/")[2])
                if k in a:
                    a[k].append(Path(n).name)
    return a


def url(f):
    return BASE + "lightcurves/" + f[4:8] + "/" + f[4:13] + "/" + f


def main():
    t = targets()
    t.to_csv(ROOT / "priority.csv", index=False)
    t = t[t.prior | (t.groupby("prior").cumcount() < 215)]
    m = plan(t.kepid)
    print(len(t), "planned", sum(map(len, m.values())), flush=True)
    with ThreadPoolExecutor(3) as pool:
        delay = 0
        for r in t.itertuples():
            k = r.kepid
            jobs = [(search(f), url(f)) for f in m[k] if not search(f).exists()]
            for i in range(15):
                if not jobs:
                    break
                if delay > 0:
                    time.sleep(delay)
                    if not fetch(jobs[0]):
                        delay = min(84, delay * 2)
                        continue
                    delay = 0
                time.sleep(0.45)
                ok = list(pool.map(fetch, jobs))
                jobs = [job for job, success in zip(jobs, ok) if not success]
                if jobs:
                    delay = 8
            if jobs:
                break
            with (ROOT / f"{k}.receipt").open("w") as h:
                for f in sorted(set(m[k])):
                    h.write(f + "," + digest(search(f)) + "\n")
            print(
                k, r.prior, len(m[k]), datetime.datetime.now(datetime.UTC), flush=True
            )


if __name__ == "__main__":
    main()
