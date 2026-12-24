"""Resolve target-level archive records. Positional blends require separate checks."""
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
from kepleris.transits.boxes import phase

KOI='https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+*+from+cumulative&format=csv'

@lru_cache(maxsize=4)
def table(path,tess):
    c=pd.read_csv(path)
    if tess:
        s=c[['tid','toidisplay','tfopwg_disp','pl_orbper','pl_tranmid','pl_trandurh']].copy()
        s.pl_tranmid-=2457000.
    else:
        s=c[['kepid','kepoi_name','koi_disposition','koi_period','koi_time0bk','koi_duration']].copy()
    s.columns=['key','name','status','period','epoch','duration']
    return {int(k):g.to_dict('records') for k,g in s.groupby('key')}

def lookup(ident,root):
    tag,num=ident.split()
    tess=tag=='TIC'
    path=Path(root)/('data/toi.csv' if tess else 'catalog/koi.csv')
    return table(path,tess).get(int(num),[])

def outside(t,known):
    mask=np.ones(len(t),bool)
    for r in known:
        p,e,d=r['period'],r['epoch'],r['duration']
        if np.isfinite([p,e,d]).all() and p>0 and d>0:
            mask &= np.abs(phase(t,p,e))>d*.85/24
    return mask
