"""Stream NASA MAST TESSCut into scratch space. Three earliest and latest sectors."""

from validate import *
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlencode
import requests, hashlib, zipfile, io, time, warnings
from astropy.io import fits
from astropy.wcs import WCS

D = Path(os.environ.get("CUT", C / "depth_cut"))
D.mkdir(exist_ok=True)


def retrieve(r, s=None):
    opt = dict(ra=round(r.ra, 7), dec=round(r.dec, 7))
    base = "https://mast.stsci.edu/tesscut/api/v0.1/"
    if s is None:
        url = base + "sector?" + urlencode(opt)
    else:
        url = (
            base + "astrocut?" + urlencode(dict(**opt, sector=s, x=7, y=7, units="px"))
        )
    path = D / (r.name + "-" + str(s))
    if not path.exists():
        for attempt in range(2):
            try:
                response = requests.get(url, timeout=65)
                response.raise_for_status()
                data = response.content
                if s is not None and data[:2] == b"PK":
                    with zipfile.ZipFile(io.BytesIO(data)) as z:
                        data = z.read(
                            next(n for n in z.namelist() if n.endswith(".fits"))
                        )
                if s is None:
                    json.loads(data)
                elif data[:6] != b"SIMPLE":
                    raise ValueError("missing FITS")
                path.write_bytes(data)
                break
            except Exception as err:
                print(r.name, s, str(err)[:50], flush=True)
                time.sleep(2 + attempt)
    return path, url


def sectors(r):
    path, url = retrieve(r)
    if not path.exists():
        return []
    ss = sorted(set(int(x["sector"]) for x in json.loads(path.read_bytes())["results"]))
    return sorted(set(ss[:3] + ss[-3:]))


def targets():
    d = pd.read_csv("targets.csv")
    return list(d[~d.known].itertuples(index=False))


def jobs():
    with ThreadPoolExecutor(3) as pool:
        rs = targets()
        seq = list(pool.map(sectors, rs))
    return [
        (r, ss[j])
        for j in [0, -1, 1, -2, 2, -3]
        for r, ss in zip(rs, seq)
        if (j >= 0 and 2 * j < len(ss)) or (j < 0 and -2 * j <= len(ss))
    ]


if __name__ == "__main__":
    work = jobs()
    print("requested", len(work), flush=True)
    with ThreadPoolExecutor(3) as pool:
        for i, (p, u) in enumerate(pool.map(lambda x: retrieve(*x), work)):
            if i % 10 == 0:
                print(i, p, p.exists(), flush=True)
