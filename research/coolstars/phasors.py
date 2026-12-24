"""Project each pixel's Fourier coefficients onto the total-aperture phase."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import maximum_filter1d

from acquire import fetch
from diagnostics import ROOT, data, save
from waves import model


def project(lc,path,star,periods):
    _,a,good,_ = data(lc)
    with fits.open(path) as h:
        d = h[1].data
        np.testing.assert_array_equal(a['CADENCENO'],d['CADENCENO'])
        ok = good & ~maximum_filter1d((a['QUALITY'].astype(int)&(4096|32768))>0, size=121)
        ok &= (d['QUALITY']==0)&np.isfinite(a['POS_CORR1']+a['POS_CORR2'])
        t = a['TIME'][ok]
        v = d['FLUX'][ok].astype(float)
        mask = (h[2].data&2)>0
        wcs = WCS(h[2].header)
        ra = star.ra + 26.4*star.pmRA/(3600000*np.cos(np.deg2rad(star.dec)))
        dec = star.dec + 26.4*star.pmDEC/3600000
        x,y = wcs.all_world2pix([[ra,dec]],0)[0]
    sap = v[:,mask].sum(1)
    np.testing.assert_allclose(sap,a['SAP_FLUX'][ok],rtol=1e-5)
    row,col = np.indices(mask.shape)
    design = np.column_stack([np.ones(len(t)), t-t.mean(), *(model(t,p) for p in periods),
                              a['POS_CORR1'][ok],a['POS_CORR2'][ok]])
    for label,m in [('all',t>0),('first',t<np.mean(t)),('last',t>=np.mean(t))]:
        keep = m.copy()
        for _ in range(4):
            beta = np.linalg.lstsq(design[keep],sap[keep],rcond=None)[0]
            diff = sap-design@beta
            keep = m & (abs(diff)<=5*1.4826*np.median(abs(diff[m])))
        fit = np.linalg.lstsq(design[keep],v[keep].reshape(keep.sum(),-1),rcond=None)[0]
        for i,p in enumerate(periods):
            z = fit[2+6*i]+1j*fit[3+6*i]
            z = z.reshape(mask.shape)
            ref = z[mask].sum()
            projected = (z*ref.conjugate()).real/abs(ref)
            for radius in [1,2]:
                inside = (abs(col-round(x))<=radius)&(abs(row-round(y))<=radius)
                cx,cy = [np.average(k[inside],weights=projected[inside]) for k in [col,row]]
                yield dict(sector=int(path.name.split('-')[1][1:]), subset=label,
                           width=2*radius+1, period=p, amplitude=abs(ref), angle=np.angle(ref),
                           dx=cx-x,dy=cy-y,distance=np.hypot(cx-x,cy-y))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("cache",type=Path)
    parser.add_argument("--output",type=Path,default=ROOT)
    a=parser.parse_args()
    hashes=pd.read_csv(ROOT/'receipts.csv').set_index('filename').sha256
    plan=pd.read_csv(ROOT/'cohort.csv').set_index('tic').loc[129764950]
    star=pd.read_csv(ROOT/'neighbours.csv').set_index('ID').loc[129764950]
    waves=pd.read_csv(a.output/'waves.csv').query("tic==129764950 and product=='PDC' and subset=='all'")
    periods=waves[['primary','second']].values[0]
    rows=[]
    for lc in [a.cache/plan.search,a.cache/plan.check]:
        path=lc.with_name(lc.name.replace('_lc.fits','_tp.fits'))
        name,digest=fetch(path)
        if hashes[name]!=digest:
            raise ValueError(f"Missing or changed file: {name}")
        rows.extend(project(lc,path,star,periods))
    save(rows,a.output/'phasors.csv')


if __name__=='__main__':
    main()
