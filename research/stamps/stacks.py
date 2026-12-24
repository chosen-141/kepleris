"""Independent Pan-STARRS cutouts at the displaced eclipse position."""

from localize import *
import requests, hashlib, time
from concurrent.futures import ThreadPoolExecutor

base = "https://ps1images.stsci.edu/cgi-bin/"
pos = dict(ra=290.2176, dec=37.85768)


def fetch(row):
    b = row["filter"]
    name = "ps" + b + ("_" + str(row.mjd) if row.type == "warp" else "")
    path = root / (name + ".fits")
    url = (
        base
        + f"fitscut.cgi?red={row.filename}&format=fits&x=290.217600&y=37.857680&size={480 if row.type == 'warp' else 760}&wcs=1&imagename=cutout_{row.shortname}"
    )
    for i in range(3):
        try:
            if not path.exists():
                r = requests.get(url, timeout=60)
                r.raise_for_status()
                assert r.content[:6] == b"SIMPLE"
                path.write_bytes(r.content)
            with fits.open(path) as h:
                shape = h[0].data.shape
            print(name, shape, flush=True)
            return [
                name,
                row.filename,
                row.mjd,
                hashlib.sha256(path.read_bytes()).hexdigest(),
            ]
        except Exception as exc:
            print(name, str(exc)[:80], flush=True)
            time.sleep(2 ** (i + 1))
    return [name, row.filename, row.mjd, "missing"]


def getall(kind):
    p = root / ("ps1" if kind == "stack" else "warp")
    if not p.exists():
        r = requests.get(
            base + "ps1filenames.py",
            params={**pos, "filters": "grizy", "type": kind},
            timeout=60,
        )
        r.raise_for_status()
        p.write_bytes(r.content)
    rows = pd.read_csv(p, sep=r"\s+")
    with ThreadPoolExecutor(2) as pool:
        L = list(pool.map(fetch, [r for _, r in rows.iterrows()]))
    pd.DataFrame(L, columns=["name", "file", "mjd", "sha256"]).to_csv(
        kind + "_frames.csv", index=False
    )


if __name__ == "__main__":
    getall("stack")
    getall("warp")
