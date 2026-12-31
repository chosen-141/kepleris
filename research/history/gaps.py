"""Measure historical eclipses independently at the known orbital period."""
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from backtest import names,data,clean,cat,pred
from diagnose import gap

def fit(t,y,w,p,q0,form,wide=False):
    def err(x):
        a,b,u,v,d,h,c=x
        return np.sqrt(w)*(c+d*np.exp(-.5*abs(((p-a+.5)%1-.5)/u)**form)+h*np.exp(-.5*abs(((p-b+.5)%1-.5)/v)**form)-y)
    starts=[(0,q0)]if not wide else [(0,.5),(-.1,.4),(0,.68),(.1,.6)]
    width=.28 if wide else .16
    def solve(a,b):
        return least_squares(err,[a,b,.03,.03,.15,.12,0],bounds=([-.16,q0-width,.01,.01,.0,.0,-.24],[.16,q0+width,.10,.10,.55,.55,.24]),loss='soft_l1',f_scale=1.5,max_nfev=200)
    s=min((solve(a,b)for a,b in starts),key=lambda z:z.cost)
    x=s.x;J=s.jac;raw=err(x)
    # Account for correlated errors across measurements in 10-day bins.
    score=J.T*(raw/(1+(raw/1.5)**2)**(-.25))
    bins=np.unique(np.floor(t/10).astype(int),return_inverse=True)[1]
    influence=np.linalg.pinv(J.T@J)@np.array([np.bincount(bins,z) for z in score])
    e=np.sqrt(np.sum(influence**2,axis=1))
    return [s.success,sum(abs(s.active_mask)),*x[:6],x[1]-x[0],np.linalg.norm(influence[1]-influence[0]),x[4]/max(e[4],1e-10),x[5]/max(e[5],1e-10)]
def run():
    models=pd.read_csv('../next/disks.csv')
    fits=[];controls=[];ticks=[]
    rng=np.random.default_rng(28380)
    for n in names:
        c=cat(n)
        m=models[(models.name==n)&(models.variant=='default')&(models.stage=='all')].copy()
        for band,t,y,e in data(n):
            t,y,w=clean(t,y,e)
            if len(t)<100:continue
            p=((t-c.E)/c.P)%1
            # Test template against 999 random rotations, one shift per 90-day block.
            # Preserve y, errors and within-block observations. Retain the true shift too.
            z=np.unique(np.floor(t/90),return_inverse=True)[1]
            for r in m.itertuples():
                L=1024
                ref=np.arange(L)/L
                model=pred(n,t,r)
                Y=y-np.average(y,weights=w)
                def corr(X):
                    X=X-np.average(X,axis=-1,weights=w)[...,None]
                    return (X@(w*Y))/np.maximum(1.e-10,np.sqrt(((X**2)@w)*np.sum(w*Y**2)))
                # Evaluate the actual geometry on a common phase grid per observation.
                base=pred(n,np.repeat(t,L),r,(ref[None,:]-p[:,None]).ravel()).reshape(-1,L)
                offsets=rng.integers(0,L,size=(999,max(z)+1))
                raw=np.rint(p*L).astype(int)
                alt=corr(base[np.arange(len(t)),(raw+offsets[:,z])%L])
                obs=corr(base[np.arange(len(t)),raw%L])
                controls.append([n,band,r.U,len(t),z.max()+1,obs,sum(alt>=obs),len(alt),np.max(alt)])
            periods=[np.ones(len(t),bool)]
            if band.startswith('MACHO'):periods.extend([t<0,t>=0])
            for part,k in enumerate(periods):
                if sum(k)<55:continue
                q=np.average(t[k],weights=w[k])
                means=[np.average(gap(t[k],6000,r.e,np.degrees(r.w),r.U,r.i),weights=w[k]) for r in m.itertuples()]
                for form in [2,3]:
                    f=fit(t[k],y[k],w[k],p[k],.5,form)
                    fits.append([n,band,part,sum(k),q,form,*f,means[0],means[-1] if len(means)>1 else np.nan])
            if n=='L07352':
                model=pred(n,t,m.iloc[0])
                for j in np.unique(np.floor(t/365.25)):
                    k=t//365.25==j
                    ticks.append([n,band,j,sum(k),np.mean(t[k]),np.std(y[k]),np.std(y[k]-model[k])])
    a=pd.DataFrame(fits,columns='target band part n day form success bounds p q width1 width2 d1 d2 measured local_error sn1 sn2 free fixed'.split())
    a.to_csv('gaps.csv',index=False,float_format='%.8g')
    pd.DataFrame(controls,columns='target band U n blocks observed above trials largest'.split()).to_csv('rotations.csv',index=False,float_format='%.8g')
    print(a[a.form==2][['target','band','part','n','bounds','measured','local_error','sn1','sn2','free','fixed']].round(4).to_string(index=False))
if __name__=='__main__':run()
