"""Frozen Kepler-92 inputs, grouped by cadence and product."""
import argparse
import hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
# Period in d, epoch in BKJD, total duration in h, expected depth in ppm.
KNOWN = {'b':(13.74883059,179.279158,6.0968,425.9),
         'c':(26.723169,147.93696,8.501,195.0),
         'd':(49.3567907,134.29533,10.954,130.2)}
TRIAL = (21.40465589,138.2738059,3.9232608,27.57372468)
BANDS = {**KNOWN,'trial':TRIAL}


def cli():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cache', type=Path, default=Path('.cache/kepler92'))
    ap.add_argument('--full', type=Path, default=Path('.cache/full'))
    return ap.parse_args()


def ensure(cache, full, manifest='inputs.csv'):
    cache.mkdir(parents=True,exist_ok=True)
    def get(row):
        f = (full if row.group=='LC' and (full/row.filename).exists() else cache)/row.filename
        if not f.exists():
            result = requests.get(row.url, timeout=90)
            result.raise_for_status()
            if hashlib.sha256(result.content).hexdigest()!=row.sha256:
                raise ValueError('Archive hash mismatch for '+row.filename)
            f.write_bytes(result.content)
        elif hashlib.sha256(f.read_bytes()).hexdigest()!=row.sha256:
            raise ValueError('Cache hash mismatch for '+row.filename)
        return row.group,f
    with ThreadPoolExecutor(2) as pool:
        return list(pool.map(get,pd.read_csv(ROOT/manifest).itertuples()))


def read(paths):
    rows = {}
    audit = []
    for group,f in paths:
        with fits.open(f) as h:
            d = h[1].data
            kep = group in ('LC','SC')
            if kep:
                assert h[0].header['KEPLERID']==6196457
            else:
                assert h[0].header['TICID']==121943724
            chunk = h[0].header['QUARTER' if kep else 'SECTOR']
            # BTJD + 2167 is BKJD.
            t = d['TIME'].astype(float)+(0 if kep else 2167)
            p = d['KSPSAP_FLUX' if group=='QLP' else 'PDCSAP_FLUX'].astype(float)
            s = d['SAP_FLUX'].astype(float)
            q = d['SAP_QUALITY' if kep else 'QUALITY']
            m = (q==0)&np.isfinite(t+p+s)
            step = np.nanmedian(np.diff(t))
            p, s = (1e6*(a[m]/np.median(a[m])-1) for a in [p,s])
            y = np.column_stack([p,s])
            rows.setdefault(group,[]).append((chunk,t[m],y,step))
            audit.append(dict(group=group,chunk=chunk,start_bkjd=t[m][0],stop_bkjd=t[m][-1],
                              clean=m.sum(),samples=len(t),cadence_minutes=1440*step,
                              noise=1.4826*np.median(abs(np.diff(p)))/np.sqrt(2)))
    pd.DataFrame(audit).to_csv(ROOT/'coverage.csv',index=False,float_format='%.10g')
    return rows


def centered(t,period,epoch):
    return (t-epoch+.5*period)%period-.5*period


def mask(t,exclude='trial',scale=1.05):
    m = np.ones(len(t),dtype=bool)
    for key,(period,epoch,hours,_) in KNOWN.items():
        if key!=exclude:
            m &= abs(centered(t,period,epoch))>scale*hours/24
    return m
