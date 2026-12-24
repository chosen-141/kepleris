"""Test extreme TESS windows for reduction sensitivity, edges and coherent oscillations."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import pywt
from scipy.stats import rankdata
from astropy.timeseries import LombScargle
from kepleris.preprocessing.curves import read,flatten,mad

def analyze(file,row):
    m,(t,f,s,b,x,y)=read(file)
    z=flatten(t,f)
    raw=flatten(t,s)
    ok=np.isfinite(z)
    ls=LombScargle(t[ok],z[ok])
    freq,power=ls.autopower(minimum_frequency=.25,maximum_frequency=80,samples_per_peak=6)
    j=power.argmax()
    ratio=freq[j]*row.period
    out={'id':m['id'],'ls_period':1/freq[j],'ls_power':power[j],'ratio':ratio}
    # Haar detail maxima at three timescales, across continuous data only.
    detail=[]
    for group in np.split(np.where(ok)[0],np.where(np.diff(t[ok])>.002)[0]+1):
        if len(group)<256:
            continue
        coeffs=pywt.wavedec(z[group],'haar',level=6,mode='symmetric')
        detail.append([np.max(abs(u))/max(mad(u),1) for u in coeffs[1:4]])
    out['wavelet']=np.max(detail)
    for sign,tag in [(1,'bright'),(-1,'dim')]:
        event=getattr(row,tag+'_time')
        width=getattr(row,tag+'_hours')/24
        inside=abs(t-event)<=width/2
        outside=(abs(t-event)>width*.60)&(abs(t-event)<width*1.6)
        nearby=abs(t-event)<=width*1.6
        edge=(np.diff(t[nearby])>.01).any() or min(event-min(t),max(t)-event)<1.6*width
        out[tag+'_gap']=edge
        for name,v in [('pdc',z),('sap',raw),('sky',b),('x',x),('y',y)]:
            delta=np.nanmedian(v[inside])-np.nanmedian(v[outside])
            out[tag+'_'+name]=delta if name in ['pdc','sap'] else delta/max(mad(v[nearby]),1.e-6)
    return out

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    root=parser.parse_args().root
    a=pd.read_csv(root/'survey.csv')
    a=a[a.id.str.startswith('TIC')&(a.stage=='blind')].reset_index(drop=True)
    rows=[analyze(root/'data'/r.file,r) for r in a.itertuples()]
    d=pd.DataFrame(rows)
    for tag in ['bright','dim']:
        times=a[tag+'_time'].to_numpy()
        d[tag+'_coincident']=(abs(times[:,None]-times[None,:])<.02).sum(axis=1)-1
    d['score']=np.mean([rankdata(v)/len(v)*100 for v in [a.bright_score,a.dim_score,d.wavelet]],axis=0)
    d.merge(a[['id','bright_time','dim_time','period','flags']]).round(7).to_csv('results/tess_checks.csv',index=False)
if __name__=='__main__':
    main()
