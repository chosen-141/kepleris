"""Resolve the residual box peaks with independent Fourier fits in each half."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.ndimage import maximum_filter1d
from kepleris.preprocessing.curves import binflux
from diagnostics import ROOT, data, save
from residuals import residual


def model(t, p):
    angle = 2*np.pi*t/p
    return np.column_stack([fn(k*angle) for k in [1,2,3] for fn in [np.cos,np.sin]])


def measure(t, flux, p):
    """Use clipped residuals to find a second frequency. Refit both on raw samples."""
    xx, yy = binflux(t,residual(t,flux,True,p),10)
    cap = np.quantile(abs(yy),.98)
    ls = LombScargle(xx, np.clip(yy,-cap,cap))
    freq, power = ls.autopower(minimum_frequency=.35,maximum_frequency=10,samples_per_peak=10)
    q = 1/freq[power.argmax()]
    parts = fit_two(t,flux,p,q)
    return dict(primary=p, second=q, power=power.max(), **parts)


def fit_two(t,flux,p,q):
    y = 1e6*(flux/np.median(flux)-1)
    # Comparison uses identical timestamps and simultaneous nuisance regressors.
    fit = np.column_stack([np.ones(len(t)), t-t.mean(), model(t,p), model(t,q)])
    mask = np.ones(len(t), dtype=bool)
    for _ in range(4):
        beta = np.linalg.lstsq(fit[mask],y[mask],rcond=None)[0]
        error = y - fit@beta
        mask = np.abs(error) <= 5*1.4826*np.median(abs(error))
    amp1, amp2 = np.hypot(*beta[2:4]), np.hypot(*beta[8:10])
    # Spectral window at the frequency separation, with the same retained cadences.
    leakage = abs(np.mean(np.exp(2j*np.pi*t[mask]*(1/p-1/q))))
    return dict(retained=mask.sum(),
                amp1_ppm=amp1, amp2_ppm=amp2, window=leakage)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("cache",type=Path)
    parser.add_argument("--output",type=Path,default=ROOT)
    args = parser.parse_args()
    plan = pd.read_csv(ROOT/'cohort.csv').set_index('tic')
    search = pd.read_csv(ROOT/'search.csv').set_index('tic')
    raw = pd.read_csv(args.output/'residuals.csv')
    rows = []
    for tic in raw.query('snr>=8 and contrast>=5 and covered>=3').tic:
        _,lc,good,_ = data(args.cache/plan.loc[tic,'search'])
        ok = good & ~maximum_filter1d((lc['QUALITY'].astype(int)&(4096|32768))>0, size=121)
        t,f,s = [lc[col][ok] for col in ['TIME','PDCSAP_FLUX','SAP_FLUX']]
        p = search.loc[tic,'rotation']
        mid = (t[0]+t[-1])/2
        for name,v in [('PDC',f), ('SAP',s)]:
            for label, which in [('all',t>0),('first',t<mid),('last',t>=mid)]:
                rows.append(dict(tic=tic, product=name, subset=label, **measure(t[which],v[which],p)))
    save(rows,args.output/'waves.csv')


if __name__ == '__main__':
    main()
