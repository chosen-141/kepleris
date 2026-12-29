"""Download paired-target 20-second SPOC light curves with published 2-min pulse flags."""

from series import ROOT, flags
from pathlib import Path
import argparse
import hashlib
import pandas as pd
import requests
import time
import concurrent.futures
from astropy.io import fits


def url(name):
    sec, tic = name.split("-")[1:3]
    loc = "/".join(tic[i : i + 4] for i in range(0, 16, 4))
    return (
        "https://stpubdata.s3.amazonaws.com/tess/public/tid/"
        + sec
        + "/"
        + loc
        + "/"
        + name
    )


def download(cache, name, source):
    p = cache / name
    if not p.exists():
        for trial in range(3):
            try:
                api = "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
                r = requests.get(
                    api + name if trial == 1 and name.endswith(".fits") else source,
                    timeout=75,
                )
                r.raise_for_status()
                if name.endswith(".fits"):
                    assert (
                        r.content.startswith(b"SIMPLE") and len(r.content) % 2880 == 0
                    )
                else:
                    assert b"TICID," in r.content[:600]
                p.write_bytes(r.content)
                break
            except Exception as ex:
                print("retry", name, ex, flush=True)
                time.sleep(2 * (trial + 1))
    if not p.exists():
        return None
    if p.suffix == ".fits":
        d = fits.getdata(p)
        print(name, len(d), flush=True)
    return [name, hashlib.sha256(p.read_bytes()).hexdigest(), source]


def main(cache):
    cache.mkdir(exist_ok=True, parents=True)
    g = flags()
    sources = {}
    for s, h in g.groupby("sector"):
        n = "s" + str(s)
        target = (
            f"https://tess.mit.edu/public/target_lists/20s/all_targets_20s_S{s}_v1.csv"
        )
        sources[n] = target
        assert download(cache, n, target)
        tic = pd.read_csv(cache / n, comment="#").TICID
        for f in h[h.tic.isin(tic)].filename.unique():
            nm = f.replace("s_lc.fits", "a_fast-lc.fits")
            sources[nm] = url(nm)

    def one(n):
        return download(cache, n, sources[n])

    with concurrent.futures.ThreadPoolExecutor(3) as e:
        data = list(e.map(one, sources))
    assert all(data)
    D = pd.DataFrame(data, columns=["filename", "sha256", "url"])
    assert D.sha256.nunique() == len(D)
    path = ROOT / "receipts.csv"
    if path.exists():
        pd.testing.assert_frame_equal(pd.read_csv(path), D)
    else:
        D.to_csv(path, index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("cache", type=Path)
    main(p.parse_args().cache)
