"""Sector 97 negative controls aligned by spacecraft cadence number."""
import argparse
from pathlib import Path

from astropy.io import fits
import pandas as pd
import numpy as np

from kepleris.validation.focus import collect, good, scatter
from run import HERE, TIC


def controls(root, cache):
    target = next(root.glob('*s0097*231090784*_lc.fits'))
    pulses = pd.read_csv(HERE/'phases.csv').query('sector == 97')
    ref = fits.getdata(target, 1)
    out = []
    for path in [target] + collect(cache, HERE/'controls_manifest.csv'):
        with fits.open(path) as h:
            d, meta = h[1].data, h[0].header
            assert (meta['SECTOR'], meta['CAMERA'], meta['CCD']) == (97, 4, 2)
            for peak in pulses.btjd:
                idx = np.nanargmin(abs(ref['TIME']-peak))
                delta = d['CADENCENO'] - ref['CADENCENO'][idx]
                clean = good(d)
                core = clean & (abs(delta)<=4)
                mask = clean & (abs(delta)>=15) & (abs(delta)<=54)
                if core.sum()<5 or mask.sum()<30:
                    raise ValueError('Incomplete control window')
                row = dict(tic=meta['TICID'], peak=peak, n=core.sum())
                for key in ['PDCSAP_FLUX','SAP_FLUX']:
                    y = d[key]
                    baseline = np.polyval(np.polyfit(delta[mask],y[mask],2),delta)
                    residual = 100*(y/baseline-1)
                    row[key+'_median_pct'] = np.median(residual[core])
                    row[key+'_scatter_pct'] = scatter(residual[mask])
                out.append(row)
    return pd.DataFrame(out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--focus', type=Path, default=Path('.cache/focus'))
    ap.add_argument('--cache', type=Path, default=Path('.cache/rotation'))
    args = ap.parse_args()
    df = controls(args.focus, args.cache)
    df.to_csv(HERE/'controls.csv', index=False, float_format='%.10g')
    print(df.query('tic == @TIC').round(5).to_string(index=False))
    print(df.query('tic != @TIC').abs().groupby('peak').max().round(5).to_string())
