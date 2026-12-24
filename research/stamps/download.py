"""Retrieve public Kepler cluster tiles by synthetic KIC, checking complete downloads."""

from pathlib import Path
import requests, concurrent.futures as cf, time, sys, hashlib

root = Path("cache")
stamp = {
    1: "2009166043257",
    2: "2009259160929",
    3: "2009350155506",
    4: "2010078095331",
    13: "2012179063303",
    17: "2013131215648",
}


def url(i, q):
    return f"https://stpubdata.s3.amazonaws.com/kepler/public/target_pixel_files/1000/{i}/kplr{i}-{stamp[q]}_lpd-targ.fits.gz"


def get(i, q):
    u = url(i, q)
    f = root / u.rsplit("/", 1)[-1]
    for attempt in range(6):
        try:
            if not f.exists():
                tmp = f.with_suffix(".part")
                with requests.get(u, stream=True, timeout=100) as r:
                    r.raise_for_status()
                    with tmp.open("wb") as out:
                        for data in r.iter_content(1024 * 256):
                            out.write(data)
                    if r.headers.get("Content-Length"):
                        assert tmp.stat().st_size == int(r.headers["Content-Length"])
                tmp.rename(f)
            with f.open("rb") as g:
                sha = hashlib.file_digest(g, "sha256").hexdigest()
            print(q, i, f.stat().st_size, sha, flush=True)
            return
        except Exception as e:
            print(e, file=sys.stderr, flush=True)
            time.sleep(3 * 2**attempt)
    raise RuntimeError(u)


if __name__ == "__main__":
    root.mkdir(exist_ok=True)
    q = int(sys.argv[1])
    with cf.ThreadPoolExecutor(3) as pool:
        list(pool.map(lambda i: get(int(i), q), sys.argv[2:]))
