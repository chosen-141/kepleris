"""Measure the phase stability of the double wave in TIC 206327797."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.signal import find_peaks
from scipy.optimize import minimize_scalar

from diagnostics import data,save
from screen import flatten

BASE = Path(__file__).parent
TREF = 4179.71850043
P0 = .223833007


def basis(t,period):
    angle = 2*np.pi*(t-TREF)/period
    return np.column_stack([np.ones(len(t)), t-t.mean(),
                            *(f(k*angle) for k in range(1,7) for f in (np.cos,np.sin))])


def coeff(t,y,period):
    X = basis(t,period)
    ok = np.isfinite(y)
    for _ in range(3):
        b = np.linalg.lstsq(X[ok],y[ok],rcond=None)[0]
        e = y-X@b
        ok = abs(e)<6*1.4826*np.nanmedian(abs(e))
    return b


def series(files):
    result = {}
    for path in files:
        _,a,m,_ = data(path)
        t = a['TIME'][m]
        tic = int(path.name.split('-')[2])
        sector = int(path.name.split('-')[1][1:])
        # Broad running median spanning approximately four cycles.
        result[tic,sector] = (t,*(flatten(t,a[k][m],4*P0) for k in ('PDCSAP_FLUX','SAP_FLUX')))
    return result


def alias(data, out):
    epochs,unit = [],[]
    for (tic,sector),(t,y,_) in data.items():
        if tic!=206327797:
            continue
        for k in np.unique((t/2).astype(int)):
            m = (t/2).astype(int)==k
            if m.sum()<500:
                continue
            b = coeff(t[m],y[m],P0)
            z = b[4]+1j*b[5]
            epochs.append(t[m].mean()-TREF)
            unit.append(z/abs(z))
    # Phase of cos+i*sin decreases as the true frequency increases.
    def coherence(df):
        return abs(np.mean(np.array(unit)*np.exp(2j*np.pi*np.array(epochs)*df)))
    grid = np.linspace(-.012,.012,4801)
    scores = np.array([coherence(df) for df in grid])
    peaks = find_peaks(scores)[0]
    rows = []
    for k in peaks[np.argsort(-scores[peaks])[:8]]:
        fit = minimize_scalar(lambda x:-coherence(x),bounds=(grid[k-1],grid[k+1]),method='bounded',
                              options={'xatol':1e-12})
        rows.append(dict(period=2/(2/P0+fit.x), coherence=-fit.fun,windows=len(unit)))
    pd.DataFrame(rows).to_csv(out/'aliases.csv',index=False,float_format='%.13g')
    return rows[0]['period']


def sectors(data,p,out):
    rows,profiles = [],[]
    for (tic,sector),(t,y,s) in sorted(data.items()):
        for product,z in [('PDC',y),('SAP',s)]:
            b = coeff(t,z,p)
            shape = basis(TREF+p*np.arange(200)/200,p)[:,2:]@b[2:]
            rows.append(dict(tic=tic,sector=sector,product=product,n=len(t),btjd=t.mean(),
                             fundamental=np.hypot(*b[2:4]),second=np.hypot(*b[4:6]),
                             fourth=np.hypot(*b[8:10]),angle2=np.arctan2(b[5],b[4]),
                             minA=min(np.r_[shape[-25:],shape[:25]]),minB=min(shape[75:125]),
                             maxA=max(shape[:100]),maxB=max(shape[100:])))
            if tic==206327797 and product=='PDC':
                j = (((t-TREF)/p%1)*100).astype(int)
                profiles.append(np.array([np.nanmedian(z[j==i]) for i in range(100)]))
    save(rows,out/'clocks.csv')
    table = pd.DataFrame(np.array(profiles).T,columns=[f'S{r["sector"]}' for r in rows
                             if r['tic']==206327797 and r['product']=='PDC'])
    table.insert(0,'phase',(np.arange(100)+.5)/100)
    table.to_csv(out/'profiles.csv',index=False,float_format='%.6g')


def image(file,p):
    _,a,m,_ = data(file.with_name(file.name.replace('_tp.fits','_lc.fits')))
    with fits.open(file) as h:
        w = WCS(h[2].header)
        mask = h[2].data&2>0
        d = h[1].data
        np.testing.assert_array_equal(a['CADENCENO'],d['CADENCENO'])
        m &= (d['QUALITY']==0)&np.isfinite(a['POS_CORR1']+a['POS_CORR2'])
        v = d['FLUX'][m].astype(float)
        np.testing.assert_allclose(v[:,mask].sum(1),a['SAP_FLUX'][m],rtol=1e-5)
    src = pd.read_csv(BASE/'sources.csv').iloc[:2]
    ra = src.ra+26.4*src.pmRA/(3.6e6*np.cos(np.deg2rad(src.dec)))
    dec = src.dec+26.4*src.pmDEC/3.6e6
    q1,q2 = w.all_world2pix(np.column_stack([ra,dec]),0)
    t = a['TIME'][m]
    j = (t/2).astype(int)
    X = np.column_stack([basis(t,p),a['POS_CORR1'][m],a['POS_CORR2'][m],
                         *(j==k for k in np.unique(j)[1:])])
    fit = np.linalg.lstsq(X,v.reshape(len(t),-1),rcond=None)[0]
    y,x = np.indices(mask.shape)
    for k in (1,2,4):
        z = (fit[2*k]+1j*fit[2*k+1]).reshape(mask.shape)
        amp = z[mask].sum()
        weights = (z*amp.conjugate()).real/abs(amp)
        for r in [1,2,3]:
            inside = (abs(x-round(q1[0]))<=r)&(abs(y-round(q1[1]))<=r)
            centre = np.array([np.average(j[inside],weights=weights[inside]) for j in (x,y)])
            yield dict(sector=int(file.name.split('-')[1][1:]),harmonic=k,width=2*r+1,
                       amplitude=abs(amp),dx=centre[0]-q1[0],dy=centre[1]-q1[1],
                       target=np.linalg.norm(centre-q1),neighbour=np.linalg.norm(centre-q2))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('cache',type=Path)
    parser.add_argument('--output',type=Path,default=BASE)
    args=parser.parse_args()
    files=[args.cache/k for k in pd.read_csv(BASE/'receipts.csv').filename if '20632779' in k]
    d = series([f for f in files if f.name.endswith('_lc.fits')])
    p = alias(d,args.output)
    sectors(d,p,args.output)
    save([r for f in files if f.name.endswith('_tp.fits') for r in image(f,p)],args.output/'spatial.csv')


if __name__=='__main__':
    main()
