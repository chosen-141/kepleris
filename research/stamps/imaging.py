"""Check SDSS frames at the displaced eclipse position."""

import requests, bz2
from concurrent.futures import ThreadPoolExecutor
from download import root


def get(b):
    path = root / f"sdss_{b}.fits"
    if path.exists():
        return
    for release in ["dr17/eboss", "dr12/boss"]:
        url = f"https://data.sdss.org/sas/{release}/photoObj/frames/301/5403/4/frame-{b}-005403-4-0191.fits.bz2"
        try:
            r = requests.get(url, timeout=75)
            print(url, r.status_code, len(r.content), flush=True)
            if r.ok:
                x = bz2.decompress(r.content)
                assert x.startswith(b"SIMPLE")
                path.write_bytes(x)
                break
        except Exception as exc:
            print(exc)


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(get, "rigzu"))
