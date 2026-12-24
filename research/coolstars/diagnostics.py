"""Exploratory checks after the first 63 Sector 104 targets were measured."""
import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import maximum_filter1d

from kepleris.preprocessing.curves import binflux, flatten
from kepleris.transits.boxes import search

ROOT = Path(__file__).resolve().parent
PAIR = [117874958, 117874959]
TIMES = [4188.4900497, 4190.0554404, 4201.8243853]
LARGE = {129740457: 4188.9873558, 129764950: 4185.9579769}
TOI = 118327550


def save(rows, path):
    pd.DataFrame(rows).to_csv(path, index=False, float_format='%.10g')


def data(path):
    with fits.open(path) as h:
        header = h[0].header
        key = header['CAMERA'], header['CCD']
        d = h[1].data
        a = {k: d[k].astype(float) for k in [
            'TIME','SAP_FLUX','PDCSAP_FLUX','SAP_BKG','POS_CORR1','POS_CORR2',
            'MOM_CENTR1','MOM_CENTR2','QUALITY','CADENCENO']}
        y, x = np.where(h[2].data & 2)
        mask = set(zip(x+h[2].header['CRVAL1P'], y+h[2].header['CRVAL2P']))
    m = np.isfinite(a['TIME']+a['SAP_FLUX']+a['PDCSAP_FLUX']) & (a['QUALITY']==0)
    return key, a, m, mask


def large(data, out):
    rows, bank = [], []
    for tic, btjd in LARGE.items():
        key, a, m, _ = data[tic]
        x = (a['TIME']-btjd)*1440
        i = np.nanargmin(abs(x))
        assert m[i]
        for start in [40, 60, 90]:
            flank = m & (x > -start) & (x < -12)
            r = dict(tic=tic, btjd=btjd, pre_minutes=start, n_pre=flank.sum(),
                     flags_10min=np.sum((a['QUALITY']!=0)&(abs(x)<10)))
            for k in ['SAP_FLUX','PDCSAP_FLUX','SAP_BKG','MOM_CENTR1','MOM_CENTR2',
                      'POS_CORR1','POS_CORR2']:
                base = np.median(a[k][flank])
                z = a[k]-base
                r['delta_'+k] = z[i]
                if k.endswith('FLUX'):
                    r[k+'_pct'] = 100*z[i]/base
                    for stop in [30, 60, 120]:
                        keep = m & (x>=-10.1) & (x<=stop+.1)
                        r[f'{k}_ED{stop}_s'] = np.trapezoid(z[keep]/base, x[keep])*60
                        r['max_gap_min'] = np.diff(x[keep]).max()
            rows.append(r)
        for other, (cam, b, good, _) in data.items():
            if cam != key or other == tic:
                continue
            j = b['CADENCENO'] - a['CADENCENO'][i]
            on = good & (abs(j)<=1)
            before = good & (j>=-30)&(j<=-6)
            if on.sum()>=2 and before.sum()>=12:
                v = b['SAP_FLUX']
                bank.append(dict(tic=tic, other=other, median_pct=100*(
                    np.median(v[on])/np.median(v[before])-1)))
    save(rows, out/'amplitudes.csv')
    save(bank, out/'concurrent.csv')


def overlapping(data, out):
    # Light in shared pixels creates correlated errors. Estimate uncertainty using
    # identical windows placed on both observed light curves simultaneously.
    _, a, m, x = data[PAIR[0]]
    _, b, n, y = data[PAIR[1]]
    print('Mask sizes, shared', len(x), len(y), len(x&y))
    np.testing.assert_array_equal(a['CADENCENO'], b['CADENCENO'])
    t, good = a['TIME'], m & n
    flux = np.column_stack([a['SAP_FLUX'], b['SAP_FLUX']])

    def residuals(i, start=60):
        # Work in sample offsets to keep one mask for both apertures.
        base = np.arange(i-start//2, i-5)
        peak = np.arange(i-2, i+6)
        base, peak = base[good[base]], peak[good[peak]]
        if len(base) < start//4 or len(peak)<6:
            return None
        excess = np.mean(flux[peak], axis=0)-np.median(flux[base], axis=0)
        return excess

    rows, moments = [], []
    for peak in TIMES:
        i = np.nanargmin(abs(t-peak))
        delta = np.arange(len(t))-i
        for tic, d in zip(PAIR, [a,b]):
            on = good & (delta >= -2) & (delta <= 5)
            baseline = good & (delta >= -30) & (delta <= -6)
            sap = d['SAP_FLUX']
            excess = np.mean(sap[on])-np.mean(sap[baseline])
            row = dict(tic=tic, btjd=peak, n=on.sum(), base_n=baseline.sum(),
                       mean_excess=excess, base_sap=np.median(sap[baseline]))
            # Difference of integrated first moments divided by the change in flux.
            for axis in [1,2]:
                coord = d['MOM_CENTR'+str(axis)]
                moment = sap*coord
                row[f'base_{axis}'] = np.mean(moment[baseline])/np.mean(sap[baseline])
                row[f'excess_{axis}'] = (np.mean(moment[on])-np.mean(moment[baseline]))/excess
                pos = d['POS_CORR'+str(axis)]
                row[f'pointing_{axis}'] = np.mean(pos[on])-np.mean(pos[baseline])
            moments.append(row)
        controls = []
        for j in range(50, len(t)-6, 40):
            if not np.isfinite(t[j]) or abs(t[j]-peak)>4 or min(abs(t[j]-np.array(TIMES)))<.08:
                continue
            base = residuals(j)
            if base is not None:
                controls.append(base)
        for minutes in [40,60,90]:
            excess = residuals(i, minutes)
            r = dict(btjd=peak, pre_minutes=minutes, tic958_excess=excess[0],
                     tic959_excess=excess[1], ratio=excess[0]/excess[1])
            if minutes == 60:
                aug = excess + np.asarray(controls)
                lo, hi = np.percentile(aug[:,0]/aug[:,1], [2.5,97.5])
                r.update(controls=len(controls), shifted_low=lo, shifted_high=hi)
            rows.append(r)
    save(rows, out/'overlap.csv')
    save(moments, out/'first_moments.csv')


def transit(star, out):
    _, a, good, _ = star
    t = a['TIME']
    rows, peaks = [], []
    for period, epoch, hours in [(8.994696789, 4179.917699672, 1.03125),
                                  (7.397216, 1357.364688, 1.3164962)]:
        for k in np.arange(np.ceil((t[good].min()-epoch)/period),
                           np.floor((t[good].max()-epoch)/period)+1):
            mid = epoch+period*k
            u = (t-mid)*24/hours
            core = good & (abs(u)<.5)
            side = good & (abs(u)<2)&(abs(u)>.7)
            row = dict(period=period, btjd=mid, n=core.sum(),
                       flagged_near=((abs(u)<1)&(a['QUALITY']!=0)).sum())
            for col in ['PDCSAP_FLUX','SAP_FLUX','SAP_BKG']:
                y = a[col]
                line = np.polyfit(u[side], y[side], 1)
                delta = np.median((y-np.polyval(line, u))[core])
                row[col] = -1e6*delta/line[1] if col.endswith('FLUX') else delta
            rows.append(row)
    save(rows, out/'toi_windows.csv')
    for guard in [0, 30, 60, 120]:
        bad = (a['QUALITY'].astype(int)&(32768|4096)) > 0
        keep = good & ~maximum_filter1d(bad, size=2*guard+1)
        for col in ['PDCSAP_FLUX','SAP_FLUX']:
            for wd in [.3,.6,1.2]:
                x,b = binflux(t[keep], flatten(t[keep], a[col][keep], wd), 10)
                top, _ = search(x,b,4600,.65,12,(.5,.8,1.2,1.8,2.5),3)
                peaks.append(dict(guard_samples=guard, flux=col, window_days=wd, **top))
    save(peaks, out/'toi_grid.csv')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('cache', type=Path)
    p.add_argument('--output', type=Path, default=ROOT)
    a = p.parse_args()
    a.output.mkdir(exist_ok=True, parents=True)
    plan = list(csv.DictReader((ROOT/'cohort.csv').open()))[:63]
    chosen = {int(row['tic']): data(a.cache/row['search']) for row in plan}
    overlapping(chosen, a.output)
    large(chosen, a.output)
    transit(chosen[TOI], a.output)


if __name__ == '__main__':
    main()
