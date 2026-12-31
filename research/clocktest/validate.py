"""Test late time shifts with different filters and Fourier estimators. Wild night injections."""
from extrapolate import *
from timing import basis
from substellar import N
rng=np.random.default_rng(4401)
def models():
    d,m=info()
    x=d.name.str.endswith('314826')&(d.t<3300)
    d['cycle']=d.cycle.astype(float)-.5*x
    for n,r in m.iterrows():
        q,b,delay,res=reconstruct(d[d.name==n],r)
        def clock(t,q=q,delay=delay):
            c=(t-q[0])/q[1]
            for _ in range(4):c+=(t-q(c)-delay(t))/q[1]
            return c%1
        yield n,q[1],clock
def design(n,band,clock):
    t,y,s=read(n,band)
    j=(abs(y-np.median(y))<1.)&(s<3*np.median(s)+.01)
    t,y,s=t[j],y[j],s[j]
    p=clock(t);w=1/(1+(s/np.median(s))**2)
    return t,y-np.median(y),s,p,w
def arg(c):return np.arctan2(c[6],c[2])/(4*np.pi)
def getop(p,w):
    D=basis(p,4)
    B=D.T*w
    return D,np.linalg.solve(B@D+1.e-6*np.eye(9),B)
def estimate(t,y,p,w,sim=None):
    D,L=getop(p,w);c=L@y
    u=y-D@c
    if sim is None:return arg(c),np.hypot(c[6],c[2]),np.std(u)
    # Fourier coefficients for a synthetic time translation of the early signal.
    beta,shifts=sim
    th=2*np.pi*np.arange(1,5)[:,None]*shifts[None,:]
    C=(beta[1:5]-1j*beta[5:])[:,None]*np.exp(-1j*th)
    z=np.vstack([np.full(len(shifts),beta[0]),C.real,-C.imag])
    # Complement with signed residuals grouped by night.
    idx=np.unique(t.astype(int),return_inverse=True)[1]
    G=np.array([np.bincount(idx,weights=q*u) for q in L])
    rand=rng.choice([-1.,1.],size=(G.shape[1],len(shifts)))
    return arg((L@D)@z+G@rand)
def run():
    results=[];sims=[];epochs=[]
    for n,P,clock in models():
        for band in ['I','V']:
            if not (X/(n+'-'+band+'.gz')).exists():continue
            t,y,s,p,w=design(n,band,clock)
            if len(t)<20:continue
            a=t<7400
            if a.sum()<18:continue
            D,L=getop(p[a],w[a])
            c=L@y[a]
            ref=arg(c)
            f=lambda z:((z-ref+.25)%.5-.25)*P*86400
            v=template(p[a],y[a],w[a],8)
            groups=np.floor((t-9600)/365.25)
            for k in list(sorted(set(groups)))+[100]:
                j=groups==k if k!=100 else t>=9600
                if sum(j)<18:continue
                phase,amp,sc=estimate(t[j],y[j],p[j],w[j])
                z,b,scatter,se=measure(p[j],y[j],s[j],w[j],v,.2499)
                epochs.append([n,band,k,j.sum(),t[j].mean(),f(phase),amp,sc,z*P*86400,se*P*86400,b])
            j=t>=9600
            if band=='V' or sum(j)<18:continue
            offsets=np.repeat([0.,300.,900.,-900.],250)
            def calc(j,h):return estimate(t[j],y[j],p[j],w[j],(c,h/(P*86400)))
            recovered=((calc(j,offsets)-calc(a,offsets*0)+.25)%.5-.25)*P*86400
            for h in np.unique(offsets):
                err=recovered[offsets==h]-h
                sims.append([n,h,len(err),np.median(err),np.median(abs(err)),sum(abs(err)<300),sum(err+h>0)])
    a=pd.DataFrame(epochs,columns='name band season n day Fourier amplitude scatter profile se scale'.split())
    a.to_csv('alternate.csv',index=False,float_format='%.8g')
    s=pd.DataFrame(sims,columns='name injected n bias mae within300 positive'.split())
    s.to_csv('recovery.csv',index=False,float_format='%.8g')
    print(s.groupby('injected')[['n','within300','positive']].sum())
    for (band,stage),g in a.groupby(['band',np.where(a.season==100,'combined',np.where(a.season>=0,'late',np.where(a.season<-6,'early','middle')))]):
        z=g.groupby('name')[['Fourier','profile']].median()
        print(band,stage,len(z),z.median().round().to_dict(),(z>0).sum().to_dict())
    b=a[(a.season>=0)&a.name.str.endswith(('314826','264774','224851','218355'))]
    print(b[['name','band','season','n','Fourier','profile','se']].round(1).to_string(index=False))
if __name__=='__main__':run()
