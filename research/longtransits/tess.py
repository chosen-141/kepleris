"""Retrieve small TESS FFI cutouts for period aliases of two known single transits."""

import json
import time
import zipfile
from io import BytesIO
from urllib.parse import urlencode

import pandas as pd
import requests

from acquire import PRE, ROOT, digest
from extra import hosts, meta

SECT = {
    4067925: [81, 82, 41, 55, 54, 74, 75, 40, 14, 15, 80],
    5005121: [82, 80, 81, 54, 14, 40, 55, 74, 75, 41],
}


def request(k, sector):
    ps = pd.read_csv(PRE / "ps")
    r = ps[ps.hostname == hosts[k]].iloc[0]
    u = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut?" + urlencode(
        dict(ra=r.ra, dec=r.dec, sector=sector, x=11, y=11, units="px")
    )
    return ROOT / f"{k}-s{sector}.fits", u


def astrocut(dest, url):
    if dest.exists():
        return True
    try:
        r = requests.get(url, timeout=75)
        if r.ok and r.content.startswith(b"PK"):
            z = zipfile.ZipFile(BytesIO(r.content))
            files = [k for k in z.namelist() if k.endswith("fits")]
            assert len(files) == 1
            f = z.read(files[0])
            assert f.startswith(b"SIMPLE") and len(f) % 2880 == 0
            dest.write_bytes(f)
            print(dest.name, len(f), flush=True)
            return True
        print(dest.name, r.status_code, r.content[:80], flush=True)
    except Exception as e:
        print(dest.name, str(e)[:65], flush=True)
    return False


def run():
    for i in range(7):
        meta()
        pending = 0
        for k in SECT:
            s = ROOT / f"{k}.sect"
            if s.exists():
                sectors = [
                    int(q["sector"]) for q in json.loads(s.read_text())["results"]
                ]
            else:
                sectors = SECT[k][:1]
            rows = []
            for sector in SECT[k]:
                if sector not in sectors:
                    continue
                f, u = request(k, sector)
                if not astrocut(f, u):
                    pending += 1
                    break
                rows.append([k, sector, f.name, u, digest(f)])
                if i == 0:
                    time.sleep(1)
            pd.DataFrame(
                rows, columns=["kic", "sector", "file", "url", "sha256"]
            ).to_csv(ROOT / f"{k}-cuts.csv", index=False)
        if not pending:
            break
        time.sleep(min(140, 38 * (i + 1)))


if __name__ == "__main__":
    run()
