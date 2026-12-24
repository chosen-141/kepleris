"""Matched local windows for both flux signs in the neighbourhood of the selected dip."""
import json
import numpy as np
from data import ROOT, TRIAL, ensure, cli, read
from timing import corrected, get_timing
from fixed import fixed, Window, shifted


def compare(groups):
    p,epoch,h,_ = TRIAL
    x = fixed(groups,TRIAL).depth.dropna()
    score = x.mean()*np.sqrt(len(x))
    periods = np.arange(19000,23001,5)/1000.
    phase = (np.arange(256)+.5)/256-.5
    null = []
    for q in periods:
        mean,n = shifted(groups,(q,epoch,h,0.),q*phase)
        null.append(np.where(n>=35,mean*np.sqrt(n),np.nan))
    a = np.stack(null)
    result = dict(period_lo=float(periods.min()),period_hi=float(periods.max()),
                  periods=len(periods),phases=len(phase),tested=a.size,
                  valid=int(np.isfinite(a).sum()),target=float(score),
                  comparison_sd=float(np.nanstd(a,ddof=1)),deepest=float(np.nanmax(a)),
                  brightest=float(-np.nanmin(a)),deep=int((a>=score).sum()),
                  bright=int((a<=-score).sum()))
    result['deeper_period_offset_score'] = [[float(periods[i]), float(periods[i]*phase[j]), float(a[i,j])]
                                              for i,j in zip(*np.where(a>=score))]
    (ROOT/'placebos.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__=='__main__':
    cfg = cli()
    lc = read(ensure(cfg.cache,cfg.full))['LC']
    curves = corrected(lc,get_timing(cfg.cache))
    compare([Window(*row) for row in curves])
