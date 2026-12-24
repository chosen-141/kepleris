"""Season-by-season, phase-referenced Fourier maps in Kepler target pixels."""
from pathlib import Path
import argparse

from astropy.io import fits
import numpy as np
import pandas as pd

from modes import ROOT,EPOCH,P,basis
from geometry import light


def quarter(h, lines, transit):
    d = h[1].data
    t = d["TIME"].astype(float)-EPOCH
    y = d["FLUX"].astype(float).reshape(len(t),-1)
    x1,x2 = d["POS_CORR1"].astype(float),d["POS_CORR2"].astype(float)
    good = (d["QUALITY"]==0) & np.isfinite(t+x1+x2)
    valid = np.isfinite(y[good]).mean(axis=0)>.95
    good &= np.all(np.isfinite(y[:,valid]),axis=1)
    t,x1,x2,y = t[good],x1[good],x2[good],y[good]
    y[:,~valid]=0.
    median = np.median(y,axis=0)
    y = (y-median)/np.sum(median)*1e6
    X = basis(t,lines.freq.to_numpy())
    dt = (t+P/2)%P-P/2
    # Full-period template padded by zero outside the transit.
    transit_column = light(dt,transit,(.3221,.2457))/2000
    X = np.column_stack([X[:,1:],transit_column])
    time = (t-t.mean())/np.ptp(t)
    B = np.column_stack([np.vander(time,6),x1,x2,x1*x2,x1*x1,x2*x2])
    xy = np.column_stack((X,y))
    xy -= B@np.linalg.lstsq(B,xy,rcond=None)[0]
    return xy,valid,h[2].data.shape


def run(cache,output):
    lines = pd.read_csv(output/"lines.csv").iloc[:44]
    geo = pd.read_csv(output/"geometry.csv").iloc[0]
    transit = [geo.a_over_R,geo.b,geo.k,geo.epoch_min/1440]
    data = {}
    for path in sorted(cache.glob("kplr007515679-*lpd-targ.fits.gz")):
        with fits.open(path,memmap=False) as h:
            # Q0 has a larger stamp and insufficient duration for a separate fit.
            if h[0].header["QUARTER"]==0:
                continue
            channel = h[0].header["CHANNEL"]
            data.setdefault(channel,[]).append(quarter(h,lines,transit))
    rows = []
    for channel,tables in sorted(data.items()):
        all_xy = np.vstack([t[0] for t in tables])
        mask = np.all([t[1] for t in tables],axis=0)
        xy = np.indices(tables[0][2])[:,].reshape(2,-1)[:,mask]
        n = len(lines)
        X = all_xy[:,:2*n+1]
        target = all_xy[:,2*n+1:][:,mask]
        beta = np.linalg.lstsq(X,target,rcond=None)[0]
        phasor = beta[:n]-1j*beta[n:2*n]
        maps = np.real(phasor*np.exp(-1j*lines.kepler_phase.to_numpy())[:,None])
        trans = beta[-1]
        for j in (0,1,3,4,16,20,31,33,35):
            s = maps[j]
            cosine = s@trans/(np.linalg.norm(s)*np.linalg.norm(trans))
            dy,dx = xy@(s/s.sum()-trans/trans.sum())
            rows.append(dict(channel=channel,id=j,quarters=len(tables),n=len(X),pixels=mask.sum(),
                             ppm=s.sum(),transit_ppm=trans.sum(),similarity=cosine,
                             d_col_px=dx,d_row_px=dy,offset_px=np.hypot(dy,dx)))
    frame = pd.DataFrame(rows)
    frame.to_csv(output/"pixels.csv",index=False,float_format="%.7g")
    print(frame.round(3).to_string(index=False))


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache",type=Path)
    ap.add_argument("--output",type=Path,default=ROOT)
    a = ap.parse_args()
    run(a.cache,a.output)
