"""Acquire Kepler-192 photometry from public MAST product files and query coverage."""

from pathlib import Path
from urllib.parse import urlencode
from concurrent.futures import ThreadPoolExecutor
import os, sys, time, csv, requests, hashlib, re

C = Path(os.environ.get("C", "cache"))
C.mkdir(parents=True, exist_ok=True)
D = Path(__file__).resolve().parent


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def save(path, records, keys):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, lineterminator="\n")
        w.writeheader()
        for r in records:
            w.writerow({k: r.get(k, "") for k in keys})


def products():
    for r in rows(D / "../newplanets/followup.csv"):
        if r["file"].endswith(".fits"):
            yield r["file"], r["url"]
    for r in (D / "../k192/pixels.txt").read_text().splitlines():
        yield r.split("/")[-1], "https://stpubdata.s3.amazonaws.com/kepler/public/" + r
    for f in [D / "../newplanets/products0.csv", D / "../newplanets/products1.csv"]:
        for r in rows(f):
            if r["file"].startswith("kplr009146018"):
                yield (
                    r["file"],
                    "https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/0091/009146018/"
                    + r["file"],
                )
    yield (
        "sectors",
        "https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=287.91791&dec=45.592869",
    )
    query = "SELECT TOP 300 obs_id,access_url,obs_collection,target_name,t_min,t_max FROM ivoa.obscore WHERE 1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',287.91791,45.592869,0.001)) AND dataproduct_type='timeseries'"
    yield (
        "mast",
        "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync?"
        + urlencode(dict(request="doQuery", lang="ADQL", format="csv", query=query)),
    )


def fetch(pair):
    n, u = pair
    p = C / n
    if p.exists():
        return True
    try:
        r = requests.get(u, timeout=50)
        print(n, r.status_code, len(r.content), r.content[:40], flush=True)
        if not r.ok:
            return False
        if n.endswith(".fits") and (
            not r.content.startswith(b"SIMPLE") or len(r.content) % 2880
        ):
            return False
        if n.endswith(".gz") and r.content[:2] != b"\x1f\x8b":
            return False
        if n in ["sectors", "mast"] and r.content[:1] == b"<":
            return False
        p.write_bytes(r.content)
        return True
    except Exception as ex:
        print(n, str(ex)[:72])
    return False


def acquire(it):
    q = list(it)
    with ThreadPoolExecutor(3) as ex:
        for step in range(7):
            m = [a for a in q if not (C / a[0]).exists()]
            if not m:
                break
            a = list(ex.map(fetch, m[:4]))
            if step == 0 or any(a):
                list(ex.map(fetch, m[4:]))
            if any(not (C / a[0]).exists() for a in q):
                time.sleep([5, 20, 40, 60, 80, 100, 0][step])


def linked():
    for n, u in products():
        for p in [os.getenv("P", ""), os.getenv("T", "")]:
            if not p:
                continue
            if (Path(p) / n).is_file() and not (C / n).exists():
                os.link(Path(p) / n, C / n)


if __name__ == "__main__":
    if "--existing" in sys.argv:
        linked()
    acquire(products())
