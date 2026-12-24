"""Select a nearby TESS cohort once, then cache and check public FITS by split."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import re
import time
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
MAST = "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
PAIRS = [(104, 105), (108, 109)]
TIC_QUERY = dict(service="Mast.Catalogs.Filtered.Tic", params=dict(
    columns="ID,ra,dec,Tmag,Teff,rad,plx,GAIA",
    filters=[dict(paramName=k, values=[dict(min=lo, max=hi)]) for k, lo, hi in
             [('Teff', 2400, 4000), ('rad', .07, .65), ('plx', 20, 1000), ('Tmag', 5, 14)]]),
    format="json", pagesize=50000)


def select(cache, output):
    def get(name, url, params=None):
        path = cache / name
        if not path.exists():
            response = requests.get(url, params=params, timeout=120)
            response.raise_for_status()
            path.write_bytes(response.content)
        return path
    data = json.loads(get("alltic", "https://mast.stsci.edu/api/v0/invoke",
                          {"request": json.dumps(TIC_QUERY)}).read_text())
    assert data["status"] == "COMPLETE" and data["paging"]["rowsTotal"] == len(data["data"])
    stars = {row['ID']: row for row in data['data']}
    def inventory(s):
        file = get(f's{s}.sh', 'https://archive.stsci.edu/missions/tess/download_scripts/'
                   f'sector/tesscurl_sector_{s}_lc.sh')
        names = re.findall(fr'-o (tess\d+-s{s:04d}-\d{{16}}-\d+-s_lc.fits)', file.read_text())
        return {int(n.split('-')[2]): n for n in names}
    plan = []
    for a, b in PAIRS:
        x, y = inventory(a), inventory(b)
        for tic in sorted(stars.keys() & x.keys() & y.keys()):
            r = stars[tic]
            plan.append(dict(tic=tic, Teff=r['Teff'], rad=r['rad'], plx=r['plx'],
                             Tmag=r['Tmag'], ra=r['ra'], dec=r['dec'], search=x[tic], check=y[tic]))
    assert len(plan) == len({r["tic"] for r in plan})
    print(len(stars), "unique TIC rows,", len(plan), "paired targets")
    with (output/'cohort.csv').open('w') as f:
        w = csv.DictWriter(f, fieldnames=plan[0].keys(), lineterminator='\n')
        w.writeheader()
        w.writerows(plan)


def fetch(path):
    for attempt in range(2):
        try:
            if path.with_suffix('.part').exists() and attempt == 0:
                tmp = path.with_suffix('.part')
            elif not path.exists():
                r = requests.get(MAST + path.name, timeout=50)
                if r.status_code == 429:
                    time.sleep(int(r.headers.get('Retry-After', 60)))
                    continue
                r.raise_for_status()
                tmp = path.with_suffix('.part')
                tmp.write_bytes(r.content)
            else:
                tmp = path
            with fits.open(tmp) as h:
                head = h[0].header
                assert head['TICID'] == int(path.name.split('-')[2])
                assert head['SECTOR'] == int(path.name.split('-')[1][1:])
                # These SPOC products can omit DATASUM. Check the complete
                # header + padded data directly via FITS one's-complement arithmetic.
                info = h[1].fileinfo()
                n = info['datLoc']+info['datSpan']-info['hdrLoc']
                raw = np.fromfile(tmp, dtype='>u4', offset=info['hdrLoc'], count=n//4)
                if raw.nbytes != n or ('CHECKSUM' in h[1].header and
                                       int(raw.sum(dtype='uint64')) % 0xffffffff):
                    raise ValueError('Invalid light curve HDU')
            if tmp != path:
                tmp.replace(path)
            return path.name, hashlib.sha256(path.read_bytes()).hexdigest()
        except Exception as error:
            message = str(error)
            time.sleep(1)
    return path.name, 'ERROR '+locals().get('message','quota')


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument("cache", type=Path)
    p.add_argument("step", choices=["select", "search", "check"])
    p.add_argument("--output", type=Path, default=ROOT)
    p.add_argument("--limit", type=int, default=None)
    a = p.parse_args()
    a.cache.mkdir(exist_ok=True, parents=True)
    if a.step == 'select':
        a.output.mkdir(exist_ok=True, parents=True)
        select(a.cache, a.output)
    else:
        rows = list(csv.DictReader((ROOT/'cohort.csv').open()))[:a.limit]
        hashes = {r['filename']:r['sha256'] for r in csv.DictReader((ROOT/'receipts.csv').open())}
        with concurrent.futures.ThreadPoolExecutor(4) as ex:
            for i, (name, code) in enumerate(ex.map(fetch, [a.cache/r[a.step] for r in rows])):
                if not code.startswith("ERROR") and name in hashes and hashes[name]!=code:
                    raise ValueError(f"Changed file: {name}")
                print(i, name, code, flush=True)
