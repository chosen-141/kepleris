"""Exploratory rotation filtering and consistency checks across the two observing orbits."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter1d

from diagnostics import data, ROOT, save
from screen import template
from kepleris.preprocessing.curves import flatten, binflux
from kepleris.transits.boxes import phase, search


def residual(t, flux, active, p):
    y = flatten(t, flux, .45)
    if not active:
        return y
    terms = [np.ones(len(t))]
    for k in range(1, 4):
        angle = 2*np.pi*k*t/p
        terms.extend([np.sin(angle), np.cos(angle)])
    X = np.column_stack(terms)
    good = np.isfinite(y)
    for _ in range(3):
        fit = X @ np.linalg.lstsq(X[good], y[good], rcond=None)[0]
        e = y-fit
        good = np.abs(e) < 5*1.4826*np.nanmedian(abs(e))
    return e


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('cache', type=Path)
    parser.add_argument('--output', type=Path, default=ROOT)
    args = parser.parse_args()
    table = pd.read_csv(ROOT/'cohort.csv').set_index('tic').join(
        pd.read_csv(ROOT/'search.csv').set_index('tic'), how='inner')
    result = []
    for tic, row in table.iterrows():
        _, lc, good, _ = data(args.cache/row.search)
        # The quality guard follows the TOI-244 diagnosis. This is a post hoc check.
        bad = maximum_filter1d((lc['QUALITY'].astype(int)&(4096|32768))>0, size=121)
        use = good & ~bad
        t, f, s = [lc[k][use] for k in ('TIME','PDCSAP_FLUX','SAP_FLUX')]
        halves = t < np.mean([t[0], t[-1]])
        r = dict(tic=tic)
        if row.power >= .15:
            x1, y1, _ = template(t[halves], f[halves], row.rotation)
            x2, y2, _ = template(t[~halves], f[~halves], row.rotation)
            r.update(r_full=np.corrcoef(x1,x2)[0,1], r_fine=np.corrcoef(y1,y2)[0,1])
        mask = np.ones(len(t), dtype=bool)
        if tic == 118327550:
            mask &= abs(phase(t,7.397216,1357.364688))>2/24
        t, f, s = t[mask], f[mask], s[mask]
        y, v = [residual(t,a,row.power>=.15,row.rotation) for a in [f,s]]
        x, b = binflux(t, y, 10)
        peak, _ = search(x,b,4600,.65,12,(.5,.8,1.2,1.8,2.5),3)
        p, e, d = peak['period'],peak['epoch'],peak['duration']/24
        counts, depths, aperture = [], [], []
        for mid in np.arange(e-p,t[-1]+d,p):
            z = (t-mid)/d
            core, left, right = abs(z)<.5, (z> -2)&(z<-.7), (z>.7)&(z<2)
            if min(core.sum(),left.sum(),right.sum())<5:
                continue
            def depth(a):
                return min(np.median(a[left]), np.median(a[right])) - np.median(a[core])
            depths.append(depth(y))
            aperture.append(depth(v))
            counts.append(core.sum())
        paired = (np.array(depths)>0)&(np.array(aperture)>0)
        r.update(period=p,epoch=e,hours=d*24,snr=peak['snr'],contrast=peak['contrast'],
                 covered=len(counts),dips_both=paired.sum(),
                 typical_depth_ppm=np.median(depths) if depths else np.nan)
        result.append(r)
    save(result,args.output/'residuals.csv')


if __name__ == '__main__':
    main()
