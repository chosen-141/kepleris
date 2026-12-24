"""Reference and in-transit pixel comparisons. Photocentres are qualitative only."""
import argparse
from pathlib import Path
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from check import ROOT, template, collect

TIC_SKY = [[287.80720746,43.18879815], [287.80992361,43.19100498], [287.81320206,43.19096380]]


def measure(cache):
    paths = collect(cache, ROOT/'pixel_inputs.csv')
    events = pd.read_csv(ROOT/'events.csv').query('secondary==0')
    rows = []
    for path in paths:
        with fits.open(path) as f:
            if '_dvt' in path.name:
                meta = {k:f[1].header[k] for k in ['TPERIOD','TEPOCH','TDUR','TDEPTH','NTRANS','MAXMES']}
                (ROOT/'spoc.json').write_text(json.dumps(meta,indent=2)+'\n')
                continue
            sector = f[0].header['SECTOR']
            positions = WCS(f[2].header).all_world2pix(TIC_SKY,0)
            aperture = (f[2].data & 2)>0
            y,x = np.indices(aperture.shape)
            xy = np.column_stack([x[aperture],y[aperture]])
            d = f[1].data
            flux = d['FLUX'][:,aperture].astype(float)
            valid = (d['QUALITY']==0)&np.isfinite(flux).all(axis=1)
            for pointing in [False,True]:
                estimates, baseline = [], []
                for t0 in events.query('sector==@sector').btjd:
                    u = d['TIME']-t0
                    design = [np.ones(len(d)), u]
                    if pointing:
                        design.extend([d['POS_CORR1'],d['POS_CORR2']])
                    X = np.column_stack(design)
                    use = valid & (abs(u)<.22) & np.isfinite(X).all(axis=1)
                    off = use & (abs(u)>.081)
                    model = np.linalg.lstsq(X[off],flux[off],rcond=None)[0]
                    expected = X[use]@model
                    w = template(u[use])
                    estimates.append(w@(expected-flux[use])/(w@w))
                    baseline.append(expected.mean(axis=0))
                a, b = np.mean(estimates,axis=0), np.mean(baseline,axis=0)
                cen = (a@xy)/a.sum()
                ref = (b@xy)/b.sum()
                dist = np.linalg.norm(cen-positions,axis=1)
                rows.append(dict(sector=sector,pointing=pointing,events=len(estimates),
                                 aperture_depth_ppm=a.sum()/b.sum()*1e6,
                                 image_r=np.corrcoef(a,b)[0,1], x=cen[0],y=cen[1],
                                 ref_x=ref[0],ref_y=ref[1],distance_target=dist[0],
                                 distance_158555992=dist[1],distance_158555991=dist[2]))
    frame = pd.DataFrame(rows)
    frame.to_csv(ROOT/'pixels.csv',index=False,float_format='%.8g')
    print(frame.round(3).to_string(index=False))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--cache', type=Path, default=Path('.cache/independent'))
    measure(ap.parse_args().cache)
