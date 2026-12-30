"""Refit the two minima separately in multiple windows. Fixed catalogue phase branch."""
from splitclock import *
from scipy.optimize import least_squares
import multiprocessing as mp
def select():
    a=pd.read_csv(C/'split.csv').set_index('name').join(catalog())
    b=a[(a.weak>6)&(abs(a.dp)<.11)&(abs(a.dq)<.16)&(abs(a['diff'])>.018)&(a['rank']>3)&(abs(a.dp+a.dq)<.09)]
    return a,b
def fit(d,P,E,p,q,k=2,smooth=1):
    t,m,s=d
    x=((t-E)/P)%1
    f=1.-10**(-.4*(m-np.median(m)))
    e=s*np.maximum(.25,1.-f)
    w0=1/np.hypot(e,max(.004,np.median(e)))
    w0/=np.median(w0)
    M=np.column_stack([np.ones(len(x)),np.cos(2*np.pi*x),np.cos(4*np.pi*x),np.sin(2*np.pi*x),np.sin(4*np.pi*x)])[:,:smooth]
    def J(z):
        pp,qq,u,v,A,B=z[:6]
        h=delta(x-pp)/u;g=delta(x-qq)/v
        a=np.exp(-.5*abs(h)**k);b=np.exp(-.5*abs(g)**k)
        r=.5*k*a*A*np.sign(h)*abs(h)**(k-1)/u
        j=.5*k*b*B*np.sign(g)*abs(g)**(k-1)/v
        return np.column_stack((r,j,r*h,j*g,a,b,M))
    def residual(z):
        pp,qq,u,v,A,B=z[:6]
        a=A*np.exp(-.5*abs(delta(x-pp)/u)**k)
        b=B*np.exp(-.5*abs(delta(x-qq)/v)**k)
        return w*(a+b+M@z[6:]-f)
    def init(z):
        a=abs(delta(x-z));y=f[a<.03]
        return np.clip(np.median(y) if len(y) else .10,.04,.9)
    z=np.r_[p,q,.027,.027,init(p),init(q),np.zeros(smooth)]
    low=np.r_[p-.065,q-.085,.005,.005,0,0,np.full(smooth,-.7)]
    high=np.r_[p+.065,q+.085,.089,.089,1.2,1.2,np.full(smooth,.7)]
    w=w0
    for i in range(3):
        result=least_squares(residual,z,jac=lambda z:J(z)*w[:,None],bounds=(low,high),max_nfev=48,ftol=2e-6)
        z=result.x
        resid=result.fun/w
        noise=max(.003,1.4826*np.median(abs(resid)))
        if i<2:w=w0*np.sqrt(np.minimum(1.,3*noise/np.maximum(1e-7,abs(resid))))
    j=np.unique((t//15).astype(int),return_inverse=True)[1]
    D=result.jac
    B=np.linalg.pinv(D.T@D)
    cov=B@np.array([np.bincount(j,h*result.fun)for h in D.T])
    u=np.eye(len(z))[1]-np.eye(len(z))[0]
    err=max(np.linalg.norm(u@cov),np.sqrt(abs(u@B@u))*noise)
    dp,dq,a,b,g,h=z[:6]
    return dict(t=t.mean(),n=len(x),p=dp,q=dq,sep=dq-dp,se=err,wp=a,wq=b,loss1=g,loss2=h,noise=noise,bound=sum(abs(result.active_mask)),ok=result.success,coverage=min(sum(abs(delta(x-dp))<a),sum(abs(delta(x-dq))<b)))
def windows(n):
    t,y,s=series(n)
    for k,ok in [('early',t<7400),('late',t>=9000),('gap',(t>=7400)&(t<9000))]:
        if ok.sum()>=60:yield k,(t[ok],y[ok],s[ok])
    for k in ('3I','4V','3V'):
        d=series(n,k)
        if len(d[0])>=60:yield k,d
def run(r):
    n=r.Index
    out=[]
    for label,d in windows(n):
        if label not in ['early','late']:break
        a=0 if label=='early' else 1
        out.append(dict(name=n,block=label,**fit(d,r.P,r.E,[r.p0,r.p1][a],[r.q0,r.q1][a])))
    return out
def summary():
    b=pd.read_csv(C/'two.csv').set_index('name')
    x=b[b.block=='early'].join(b[b.block=='late'],rsuffix='2').join(catalog())
    x['change']=x.sep2-x.sep
    x['weight']=abs(x.change)/np.sqrt(x.se**2+x.se2**2+.002**2)
    x['common']=x.p2-x.p+.5*x.change
    x['strength']=x[['loss1','loss2']].min(axis=1)/x.noise
    x['strength2']=x[['loss12','loss22']].min(axis=1)/x.noise2
    ok=x[(x.bound==0)&(x.bound2==0)&x.ok&x.ok2&(x.coverage>=5)&(x.coverage2>=5)&(x.strength>1.3)&(x.strength2>1.3)&(x.weight>7)&(abs(x.change)>.018)&(abs(x.common)<.07)]
    return x,ok.sort_values('weight',ascending=False)
if __name__=='__main__':
    a,b=select();print('refit',len(b),flush=True)
    with mp.get_context('fork').Pool(3)as pool:
        v=[]
        for i,d in enumerate(pool.imap(run,(pd.Series(r._asdict()) for r in b.itertuples())),1):
            v+=d
            if i%250==0:print(i,flush=True)
    pd.DataFrame(v).to_csv(C/'two.csv',index=False,float_format='%.10g')
    x,v=summary()
    print(len(v),v.note.value_counts())
    v['ra dec P E old note n n2 p q p2 q2 sep sep2 se se2 change weight common'.split()].to_csv(C/'changing.csv',float_format='%.10g')
