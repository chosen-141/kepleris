"""Exploratory shorter-duration search after seeing the full baseline results."""
import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter1d

from diagnostics import ROOT, data
from residuals import residual
from screen import measure, binflux, search, phase, mad


def series(file, row):
    _,fields,clean,_ = data(file)
    bad = maximum_filter1d((fields['QUALITY'].astype(int)&(4096|32768))>0, size=121)
    use = clean & ~bad
    t,y,s = [fields[k][use] for k in ('TIME','PDCSAP_FLUX','SAP_FLUX')]
    z,v = [residual(t,f,row.power>=.15,row.rotation) for f in (y,s)]
    good = np.isfinite(z+v)
    return t[good],z[good],v[good]


def fixed(series,p,e,d):
    t,z,v = series
    depth,z1,n = measure(t,z,p,e,d)
    _,z2,_ = measure(t,v,p,e,d)
    return [depth,z1,z2,n]


def run(cache,out):
    plan = pd.read_csv(ROOT/'cohort.csv').set_index('tic')
    sample = pd.read_csv(out/'search.csv').set_index('tic')
    with (out/'guard.csv').open('w') as f:
        writer = csv.writer(f,lineterminator='\n')
        columns = ['ppm','pdc_z','sap_z','covered']
        writer.writerow(['tic','period','epoch','duration','snr','contrast',*columns,
                         *('check_'+col for col in columns)])
        for tic, row in sample.iterrows():
            a = series(cache/plan.loc[tic,'search'],row)
            x,b = binflux(*a[:2],10)
            # Clip both tails to limit the influence of rare major artifacts.
            b = np.clip(b,-9*mad(b),5*mad(b))
            peak,_ = search(x,b,6000,.39,10,(.5,.83333,1.16667,1.5,1.83333,2.16667),3)
            p,e,d = (peak[k] for k in ('period','epoch','duration'))
            prior = fixed(a,p,e,d)
            check = fixed(series(cache/plan.loc[tic,'check'],row),p,e,d)
            writer.writerow([tic, *(f'{q:.11g}' for q in [p,e,d,peak['snr'],peak['contrast'],*prior,*check])])
            f.flush()


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('cache',type=Path)
    parser.add_argument('--output',type=Path,default=Path(__file__).parent)
    args=parser.parse_args()
    run(args.cache,args.output)
