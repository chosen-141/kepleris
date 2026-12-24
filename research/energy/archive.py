"""Calibration observations for estimating a TESS-band fluence scale."""

from pathlib import Path
import requests, sys
from concurrent.futures import ThreadPoolExecutor

urls = {
    "vega.fits": "https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits",
    "tess.xml": "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=TESS/TESS.Red",
    "stassun.pdf": "https://arxiv.org/pdf/1706.00495",
    "tess.txt": "https://heasarc.gsfc.nasa.gov/docs/tess/data/tess-response-function-v2.0.csv",
}


def acquire(cache):
    cache.mkdir(parents=True, exist_ok=True)

    def load(name):
        p = cache / name
        if p.exists():
            return
        try:
            r = requests.get(urls[name], timeout=60)
            r.raise_for_status()
            print(name, len(r.content), r.content[:35], flush=True)
            p.write_bytes(r.content)
        except Exception as e:
            print(e)

    with ThreadPoolExecutor(3) as pool:
        list(pool.map(load, urls))


if __name__ == "__main__":
    acquire(Path(sys.argv[1]))
