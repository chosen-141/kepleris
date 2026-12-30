"""Targeted Kepler and Gaia acquisition for KIC 6521045."""

from acquire import BASE, fetch, digest, PRE, search
from external import requests_for
import numpy as np, pandas as pd
import os, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

CACHE = Path(os.environ["K100"])
CACHE.mkdir(exist_ok=True, parents=True)
prefix = "0065/006521045/kplr006521045-"
paths = {
    "short.fits": "lightcurves/" + prefix + "2010049094358_slc.fits",
    "pixels.fits.gz": "target_pixel_files/" + prefix + "2010078095331_lpd-targ.fits.gz",
    "spix.fits.gz": "target_pixel_files/" + prefix + "2010049094358_spd-targ.fits.gz",
    "month1.fits": "lightcurves/" + prefix + "2010019161129_slc.fits",
    "month3.fits": "lightcurves/" + prefix + "2010078100744_slc.fits",
}
urls = {k: BASE + v for k, v in paths.items()}
urls.update(dict(requests_for(6521045)))


def one(item):
    name, url = item
    f = CACHE / name
    if not f.exists():
        fetch((f, url))
    if f.exists():
        print(name, f.stat().st_size, flush=True)
    return f.exists()


def run():
    for i in range(5):
        todo = [(n, u) for n, u in urls.items() if not (CACHE / n).exists()]
        if not todo:
            break
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(one, todo))
        pd.DataFrame(
            [
                [n, u, digest(CACHE / n) if (CACHE / n).exists() else "failed"]
                for n, u in urls.items()
            ],
            columns=["file", "url", "sha256"],
        ).to_csv("sources.csv", index=False)
        if all((CACHE / n).exists() for n in paths):
            break
        time.sleep(min(120, 30 * (i + 1)))


if __name__ == "__main__":
    run()
