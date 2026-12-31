"""Global period search, era deletion and conditional wild bootstrap on extracted time shifts."""
import numpy as np
import pandas as pd
from astropy.time import Time

def scan(t,y,s,degree,offsets):
    # Matrix columns of y are different data sets sampled at the same times.
    x=(t-6500.)/3652.5
    D=np.vander(x,degree+1,increasing=True)
    if offsets:
        for col in (t<5200,t<1800):
            if col.any() and not col.all():D=np.column_stack((D,col))
    w=1./np.hypot(s,np.median(s))
    A=D*w[:,None]
    freq=np.linspace(1/6000,1/500,2401)
    phase=2*np.pi*freq[:,None]*(t-6500.)
    G=np.stack((np.cos(phase),np.sin(phase)),axis=2)*w[None,:,None]
    Q=np.linalg.qr(A)[0]
    G-=Q@(Q.T@G)
    R=np.linalg.qr(G)[0].transpose(0,2,1).reshape(-1,len(x))
    def choose(Y):
        q=(R@(Y*w[:,None])).reshape(len(freq),2,-1)
        return freq[np.argmax((q*q).sum(1),axis=0)]
    def basis(z,f):
        ph=2*np.pi*f[:,None]*(z-6500.)
        B=np.vander((z-6500)/3652.5,degree+1,increasing=True)
        if offsets:B=D
        return np.concatenate([np.tile(B,(len(f),1,1)),np.stack([np.cos(ph),np.sin(ph)],axis=2)],axis=2)
    def fit(Y):
        f=choose(Y)
        M=basis(t,f)*w[None,:,None]
        c=(np.linalg.pinv(M)@(Y.T*w)[:,:,None])[:,:,0]
        return f,c
    return basis,fit,D

def run():
    rng=np.random.default_rng(432671)
    d=pd.read_csv('cloud_shifts.csv').query('half==-1')
    h=pd.read_csv('historical.csv')
    models=pd.read_csv('cloud_models.csv').query("model=='cycle'")
    days=Time(['2027-01-15','2030-01-15']).jd-2450000.
    tests=[]; stats=[]
    for m in models.itertuples():
        a=d[d.name==m.name]
        b=h[h.name==m.name].groupby('k')[['day','observed','err']].mean()
        t=np.r_[b.day,a.day]
        y=np.r_[b.observed,a.phase]*m.P*86400
        s=np.r_[b.err,a.err]*m.P*86400
        for tag,j in [('early',t<5200),('late',t>=5200),('OGLE',t>=1800)]:
            if j.sum()<8 or (~j).sum()<3:continue
            basis,fit,D=scan(t[j],y[j],s[j],1,False)
            f,c=fit(y[j,None])
            pred=basis(t[~j],f)[0]@c[0]
            w=1./np.hypot(s[j],np.median(s[j]))
            line=basis(t[~j],f)[0,:,:2]@np.linalg.lstsq(D*w[:,None],w*y[j],rcond=None)[0]
            r=y[~j]-pred
            tests.append([m.name,tag,j.sum(),(~j).sum(),1/f[0],np.median(abs(r)),np.median(abs(y[~j]-line)),np.median(abs(r-np.median(r))),np.sum(abs(r)<abs(y[~j]-line))])
        if not m.name.endswith(('20642','05057','02828')):continue
        for degree in (1,2):
            for offsets in (False,True):
                basis,fit,D=scan(t,y,s,degree,offsets)
                f,c=fit(y[:,None])
                B=basis(t,f)[0]
                model=B@c[0]
                w=1./np.hypot(s,np.median(s))
                lev=np.sum(np.linalg.qr(B*w[:,None])[0]**2,axis=1)
                resid=(y-model)/np.sqrt(1-lev)
                for width in (365.25,1095.75):
                    groups,idx=np.unique(np.floor((t-100)/width),return_inverse=True)
                    vals=[]
                    for _ in range(32):
                        Y=model[:,None]+resid[:,None]*rng.choice([-1.,1.],size=(len(groups),128))[idx]
                        F,C=fit(Y)
                        ph=2*np.pi*F[:,None]*(days-6500.)
                        speed=2*np.pi*299792.458/86400*F[:,None]*(C[:,[-1]]*np.cos(ph)-C[:,[-2]]*np.sin(ph))
                        vals.extend(zip(1/F,np.linalg.norm(C[:,-2:],axis=1),speed[:,1]-speed[:,0]))
                    stats.append([m.name,degree,offsets,width,len(groups),len(vals),1/f[0],*np.quantile(vals,[.025,.50,.975],axis=0).T.ravel()])
    for name,z,cols in [('eras',tests,'name train n_train n_test period cycle_mae line_mae centered_mae wins'),('wild',stats,'name degree offsets days blocks draws period Tlo Tmid Thi Alo Amid Ahi vlo vmid vhi')]:
        g=pd.DataFrame(z,columns=cols.split())
        g.to_csv(name+'.csv',index=False,float_format='%.9g')
        print(g[g.name.str.endswith(('20642','05057','02828'))].round(2).to_string(index=False))
if __name__=='__main__':run()
