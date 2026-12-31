"""Conditional test of the short SMC-03437 prediction after inspecting model differences."""
from robustness import scan
import pandas as pd
import numpy as np
from astropy.time import Time

def run():
    rng=np.random.default_rng(3124)
    d=pd.read_csv('cloud_shifts.csv').query('half==-1')
    a=d[d.name.str.endswith('03437')]
    t,y,s=a.day.values,a.phase.values,a.err.values
    g=pd.read_csv('cloud_models.csv')
    P=g[g.name.str.endswith('03437')].P.iloc[0]
    dates=Time(['2027-01-15','2027-10-15']).jd-2450000
    results=[]
    for offsets in (False,True):
        for deg in (1,2):
            basis,fit,D=scan(t,y,s,deg,offsets)
            f,c=fit(y[:,None])
            design=basis(t,f)[0]
            model=design@c[0]
            w=1/np.hypot(s,np.median(s))
            lev=np.sum(np.linalg.qr(design*w[:,None])[0]**2,axis=1)
            err=(y-model)/np.sqrt(1-lev)
            for duration in (365.25,1095.75):
                b,i=np.unique(np.floor((t-100)/duration),return_inverse=True)
                estimates=[]
                for j in range(32):
                    Y=model[:,None]+err[:,None]*rng.choice([-1.,1.],(len(b),128))[i]
                    F,C=fit(Y)
                    theta=2*np.pi*F[:,None]*(dates-6500)
                    v=2*np.pi*P*299792.458*F[:,None]*(-C[:,[-2]]*np.sin(theta)+C[:,[-1]]*np.cos(theta))
                    estimates.extend(zip(1/F,v[:,1]-v[:,0]))
                z=np.asarray(estimates)
                results.append([offsets,deg,duration,len(b),len(z),sum(z[:,1]<0),*np.quantile(z,[.025,.5,.975],axis=0).T.ravel()])
    r=pd.DataFrame(results,columns='offsets degree days blocks draws negative Tlo Tmid Thi vlo vmid vhi'.split())
    r.to_csv('quick.csv',index=False,float_format='%.9g')
    print(r.round(2).to_string(index=False))
if __name__=='__main__':run()
