"""Fetch public TESS stamps and TESSCut images around TIC 206556679."""

from pathlib import Path
import requests, hashlib, time, concurrent.futures, sys
from astropy.io import fits
import pandas as pd

D = Path(__file__).resolve().parent
C = D.parent / "coolstars"
row = pd.read_csv(C / "cohort.csv").set_index("tic").loc[206556679]


def product_urls(nm):
    base = "tess/public/tid/" + nm.split("-")[1] + "/0000/0002/0655/6679/" + nm
    return [
        "https://stpubdata.s3.amazonaws.com/" + base,
        "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/" + nm,
        "https://archive.stsci.edu/missions/tess/tid/" + base.split("/tid/")[-1],
        "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/" + nm,
    ]


def download(item):
    cache, nm, fast = item
    for u in product_urls(nm):
        try:
            with requests.get(u, timeout=70, stream=True) as r:
                print(
                    nm,
                    r.status_code,
                    r.headers.get("content-length", ""),
                    u[:38],
                    flush=True,
                )
                if r.status_code == 200:
                    path = cache / nm
                    content = r.content
                    assert content.startswith(b"SIMPLE") and len(content) % 2880 == 0
                    path.write_bytes(content)
                    h = fits.getheader(path)
                    assert h["TICID"] == 206556679
                    return [nm, len(content), hashlib.sha256(content).hexdigest(), u]
                if r.status_code == 429:
                    time.sleep(int(r.headers.get("Retry-After", "60")))
        except Exception as e:
            print(type(e).__name__, flush=True)
        time.sleep(2)
    return None


def run(cache, fast):
    cache.mkdir(parents=True, exist_ok=True)
    names = [
        s.replace("s_lc.fits", "a_fast-tp.fits" if fast else "s_tp.fits")
        for s in [row.search, row.check]
    ]
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        out = list(pool.map(download, [(cache, n, fast) for n in names]))
    pd.DataFrame(
        [r for r in out if r], columns=["file", "bytes", "sha256", "url"]
    ).to_csv(cache / ("fast.csv" if fast else "slow.csv"), index=False)


if __name__ == "__main__":
    run(Path(sys.argv[1]), "--fast" in sys.argv)
