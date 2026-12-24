"""Follow-up only. Run on the known Kepler-1517 b signal without injecting a transit."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from kepleris.preprocessing.curves import read,flatten,mad
from kepleris.transits.oscillators import clean
from kepleris.transits.boxes import phase,search
from kepleris.crossmatching.ephemerides import lookup

def template(dt,hours):
    return np.clip((.5-np.abs(dt)*24/hours)/.2,0,1)

def events(t,y,p,e,q):
    # Per-event timing and depth after a robust local linear baseline fit.
    rows=[]
    for k in np.unique(np.rint((t-e)/p)).astype(int):
        dt=t-(e+k*p)
        ok=(abs(dt)<.22)&np.isfinite(y)
        u,z=dt[ok],y[ok]
        if (abs(u)<.05).sum()<3 or min((u<-.08).sum(),(u>.08).sum())<3:
            continue
        def residual(v):
            offset,depth,duration,b0,b1=v
            return z-b0-b1*u+depth*template(u-offset,duration)
        fit=least_squares(residual,[0,2000,2.7,0,0],bounds=([-.04,0,1,-1e5,-1e6],[.04,6000,5,1e5,1e6]),
                          loss='soft_l1',f_scale=250)
        off,depth,duration=fit.x[:3]
        rows.append(dict(quarter=q,cycle=k,bkjd=e+k*p+off,oc_min=off*1440,depth_ppm=depth,hours=duration))
    return rows

def tls(t,y):
    from transitleastsquares import transitleastsquares
    valid=np.isfinite(y)
    model=transitleastsquares(t[valid],1+y[valid]*1e-6,verbose=False)
    result=model.power(period_min=1,period_max=15,oversampling_factor=3,use_threads=1,
                       show_progress_bar=False,verbose=False)
    return result.period,result.SDE,result.T0,result.duration*24

def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    args=p.parse_args()
    known=lookup('KIC 7515679',args.root)[0]
    period,epoch=known['period'],known['epoch']
    rows=[]
    runs=[]
    for file in sorted((args.root/'catalog').glob('kplr007515679-*_llc.fits')):
        m,a=read(file)
        t=a[0]
        y,fs=clean(a)
        rows.extend(events(t,y,period,epoch,m['segment']))
        for label,z in [('raw',flatten(t,a[1])),('clean',y)]:
            bls,_=search(t,z,6000,1,40,(1.5,2.5,4,6),4)
            r=dict(quarter=m['segment'],mode=label,bls=bls['period'])
            if label=='clean':
                r['tls'],r['sde'],r['epoch'],r['hours']=tls(t,z)
            runs.append(r)
            print(r,flush=True)
    df=pd.DataFrame(rows)
    df.to_csv('results/control_events.csv',index=False,float_format='%.10g')
    pd.DataFrame(runs).to_csv('results/control_search.csv',index=False,float_format='%.10g')
    rng=np.random.default_rng(198)
    stats=[]
    for _ in range(2000):
        b=pd.concat([g.iloc[rng.integers(len(g),size=len(g))] for _,g in df.groupby('quarter')])
        pp,ee=np.polyfit(b.cycle,b.bkjd,1)
        stats.append([pp,ee,np.median(b.depth_ppm),np.median(b.hours)])
    fit=np.polyfit(df.cycle,df.bkjd,1)
    results=pd.DataFrame(np.percentile(stats,[2.5,50,97.5],axis=0),columns=['period','epoch','depth_ppm','hours'])
    results['quantile']=[.025,.5,.975]
    results.to_csv('results/control_bootstrap.csv',index=False,float_format='%.11g')
    print(results,fit)
if __name__=='__main__':
    main()
