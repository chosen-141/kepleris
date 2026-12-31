"""Test the mission-wide step hypothesis using other planetary systems."""
import numpy as np,pandas as pd
from pathlib import Path
from scipy.optimize import minimize_scalar
from scipy.stats import t as student
D=Path('../ephemerides')
def solve(X,y,e):
    B=X.T/e**2
    L=np.linalg.pinv(B@X)@B
    z=L@y
    r=y-X@z
    q=np.sum((r/e)**2)
    h=(X.T*L).sum(0)
    se=np.maximum(np.linalg.norm(L*e,axis=1)*np.sqrt(max(1,q/(len(y)-len(z)))),np.linalg.norm(L*(r/np.maximum(.02,1-h)),axis=1))
    return z,se,q
def pool(d):
    y=d.step.values;e=d.se.values
    def reml(tau):
        w=1/(e*e+tau*tau)
        return -np.log(w).sum()+np.log(w.sum())+np.sum(w*(y-np.average(y,weights=w))**2)
    a=minimize_scalar(reml,bounds=(0,500),method='bounded')
    tau=a.x if a.fun<reml(0) else 0.
    w=1/(e*e+tau*tau)
    z=np.average(y,weights=w)
    se=(max(1,np.sum(w*(y-z)**2)/(len(y)-1))/w.sum())**.5
    return z,se,tau
def run():
    a=pd.concat(pd.read_csv(f)for f in sorted(D.glob('timings_*.csv')))
    a=a[a.ok&(a.depth>8*a.err_depth)&(a.error<6)]
    rates=pd.read_csv(D/'rates.csv')
    res=[];steps=[]
    for label in ['pdc','linear','sap','floor']:
        mode=label if label!='floor'else 'pdc'
        ids=rates[rates.variant==label].set_index('kic')
        for k,r in ids.iterrows():
            d=a[(a.kic==k)&(a['mode']==mode)]
            t=(d.bkjd.values-800)/365.25
            j=d.file.str.startswith('T').values
            y=d['shift'].values*60
            e=d.error.values*60
            if label=='floor':e=np.hypot(e,np.where(j,20,3))
            X=np.column_stack([np.ones(len(y)),t,j])
            z,s,q=solve(X,y,e)
            steps.append([label,r['name'],k,z[2],s[2],q,len(y)-3])
            if k==11446443:
                ep=pd.read_csv(D/'targets.csv').iloc[0]
                target=(t,j,y,e,ep.period)
        b=pd.DataFrame(steps,columns='variant name kic step se chi dof'.split())
        for remove in [False,True]:
            g=b[(b.variant==label)&~b.name.isin(['TrES-2 b','HAT-P-7 b']+(['KOI-13 b']if remove else []))]
            est,sig,tau=pool(g)
            lo=[pool(g.drop(i))[0]for i in g.index]
            t,j,y,e,P=target
            X=np.column_stack([np.ones(len(y)),t,t*t,j])
            err=student.ppf(.975,len(g)-1)*sig
            for extra in [0.,20.,60.]:
                z,s,Q=solve(np.vstack([X,[0.,0.,0.,1.]]),np.r_[y,est],np.r_[e,np.hypot(sig,extra)])
                k=2000*P/365.25
                res.append([label,remove,len(g),est,sig,tau,est-err,est+err,min(lo),max(lo),extra,k*z[2],k*s[2],Q])
    b.to_csv('steps.csv',index=False,float_format='%.9g')
    out=pd.DataFrame(res,columns='variant omit13 n center se tau low high loo_min loo_max extra rate rate_se chi'.split())
    out.to_csv('common_clock.csv',index=False,float_format='%.9g')
    print(out[out.extra==0].round(3).to_string(index=False))
if __name__=='__main__':run()
