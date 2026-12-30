"""Conditional differential eclipse projection and curvature checks. No physical orbit claim."""
from drift import *
from scipy.optimize import minimize_scalar
def split():
    for k,d in intervals():
        if k=='V':continue
        n={'III':3,'early':3,'middle':1,'late1':2,'late2':2}[k]
        for i,j in enumerate(np.array_split(np.arange(len(d[0])),n)):
            obs=[a[j]for a in d]
            tag=k+'_'+str(i)
            yield fit(tag,obs,h=6)[0]
def fitcurve(x,y,s,L):
    Z=L.T/s**2
    beta=np.linalg.solve(Z@L,Z@y)
    return beta,L@beta,np.sum(((L@beta-y)/s)**2)
def compare(df,floor=.004):
    d=df[(df.bound==0)&(df.se<.02)].copy()
    x=(d['mean'].to_numpy()-7000)/365.25
    y=d.sep.to_numpy()-.5;s=np.hypot(d.se.to_numpy(),floor)
    out=[]
    def design(k,x):
        if k<=3:return np.vander(x,int(k),increasing=True)
        return np.column_stack((np.cos(x*2*np.pi/k),np.sin(x*2*np.pi/k)))
    pred=np.array([11000,11700,12400,13200,14300])
    for k in np.r_[1.,2.,3.,np.arange(22,200.1,.2)]:
        L=design(k,x);b,m,chi=fitcurve(x,y,s,L)
        model={1:'constant',2:'line',3:'quadratic'}.get(k,'cosine')
        eproj=np.linalg.norm(b)*np.pi/2 if k>3 else np.nan
        out.append(dict(model=model,trial=k,chi=chi,projected_e=eproj,x0=b[0],x1=b[1]if len(b)>1 else 0,x2=b[2]if len(b)>2 else 0,**{'hjd'+str(t):z for t,z in zip(pred,.5+design(k,(pred-7000)/365.25)@b)}))
    v=pd.DataFrame(out)
    a=v[v.model=='cosine'];best=a.loc[a.chi.idxmin()]
    t=a[a.chi<best.chi+4].trial
    print(floor,'used',len(d),'constant linear quadratic cosine',v.chi.iloc[:3].round(2).tolist(),round(best.chi,2),'trial',round(best.trial,2),'amplitude',round(best.projected_e,4),'range',t.min(),t.max())
    key=v.iloc[:3].copy()
    return pd.concat((key,pd.DataFrame([best]),a.iloc[::20])).drop_duplicates().assign(floor=floor,n=len(d))
def wild():
    # Calibrate a *fixed* separation contrast in highly dissimilar observing windows.
    # 4096 block sign trials per window against a symmetric fixed-profile null.
    T=pd.read_csv('secondaries.csv').set_index('name').loc[NAME];R=catalog().loc[NAME]
    rng=np.random.default_rng(823488);allrows=[];res=[]
    for label,data in intervals():
        if label=='V':continue
        t,y,s=data;a=(t-R.E)/R.P;b=(t-T.ref)/T.trialP;F=10**(-.4*(y-np.median(y)))-1
        s=s*(F+1);w=1/(s**2+np.median(s)**2);w/=w.mean()
        P=basis(a,1,range(1,11));X=np.column_stack((np.ones(len(t)),P,basis(b,1,range(1,9))))
        Z=X.T*w
        for k in range(3):
            W=np.linalg.solve(Z@X+.01*np.eye(X.shape[1]),Z);c=W@F;r=F-X@c
            if k<2:Z=X.T*(w*np.minimum(1,4*np.median(abs(r))*1.4826/np.maximum(abs(r),1e-8)))
        # Put the same residual pulse pair in every time window.
        static=-.1*np.exp(-.5*(delta(b,0)/.028)**2)-.075*np.exp(-.5*(delta(b,.48)/.027)**2)
        q=np.unique((t//15).astype(int),return_inverse=True)[1]
        U=np.array([np.bincount(q,row*r)for row in W[-16:]])
        base=W[-16:]@(X[:,:21]@c[:21]+static)
        B=base+rng.choice([-1.,1.],(4096,U.shape[1]))@U.T
        z=np.arange(512)/512
        H=basis(z,1,range(1,9)).T
        def measure(b):
            g=b@H
            return (np.argmin(g+(abs(delta(z,.48))>.125)*2,axis=-1)-np.argmin(g+(abs(delta(z,0))>.1)*2,axis=-1))%512/512
        v=measure(B);obs=measure(c[-16:])
        res.append((obs,v));allrows.append(dict(block=label,observed=obs,median=np.median(v),q005=np.quantile(v,.005),q995=np.quantile(v,.995)))
    pd.DataFrame(allrows).to_csv('fixedshape.csv',index=False)
    diff=res[0][0]-res[-1][0];n=res[0][1]-res[-1][1]
    print('contrast',diff,'extremes',sum(abs(n)>=abs(diff)),len(n))
if __name__=='__main__':
    a=pd.DataFrame(list(split()));a.to_csv('chunks.csv',index=False,float_format='%.9g')
    b=pd.concat([compare(a,u) for u in (.002,.004,.008)])
    b.to_csv('trials.csv',index=False,float_format='%.9g')
    wild()
