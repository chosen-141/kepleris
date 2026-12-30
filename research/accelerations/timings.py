"""Phase-free sector timings using catalogue period. No OGLE rate or phase correction in the fold."""
from space import *
def free(p,v,out):
    sec=int(p.name.split('-s')[-1].split('.')[0])
    t,A,r,dx,dy=getfits(p)
    R,_,b=ephem(v)
    if len(t)<120:return
    w=A[:,r>2.8]
    w=np.clip(w/np.maximum(.01,medsig(w)), -10.,10.)
    U=w@np.linalg.eigh(w.T@w)[1][:,-10:][:,::-1]
    g=np.cumsum(np.r_[0,np.diff(t)>.8])
    B=np.array([(g==i)*np.ones(len(t)) for i in np.unique(g)]).T
    ap=np.exp(-.5*(r/.74)**2)
    y=remove(orth(np.column_stack((B,U[:,:5]))),A@ap)
    j=abs(y-np.median(y))<7*max(.01,medsig(y))
    y=A[j]@ap;t=t[j]
    n=2048;shift=np.arange(n)/n
    W=rotvec(b,shift)
    # Sector-local phases are measured independently of OGLE-IV d1 and d2.
    X=basis((t-R.E)/R.P,1,np.arange(1,len(b)//2+1))
    for npc in [2,5,10]:
        Z=orth(np.column_stack((B[j],U[j,:npc])))
        F=remove(Z,y);H=remove(Z,X)
        sig=medsig(F)
        z=(W@(H.T@F))/(np.sqrt(np.sum((W@(H.T@H))*W,axis=1))*sig)
        i=z.argmax();d2=(z[i-1]+z[(i+1)%n]-2*z[i])
        sh=delta((i+.5*(z[i-1]-z[(i+1)%n])/d2)/n,0.)
        err=1/(n*np.sqrt(max(1.e-9,-d2*z[i])))
        peak=z[abs(delta(shift,sh))>.18].max()
        out.append(dict(target=v,sector=sec,t=t.mean(),n=len(t),pcs=npc,shift=sh,sig=err,score=z[i],other=peak,offset_days=-sh*R.P))
def design(t):return np.vander((t-9500)/2556.75,3,increasing=True)
def fit(g,v):
    # Unwrap on the full orbital cycle, permitting unequal eclipse depths.
    R=clocks().loc[code(v)]
    g=g.sort_values('t')
    x=design(g.t.to_numpy())
    y=np.unwrap(g['shift'].to_numpy(),period=1.)
    err=g.sig.to_numpy(); w=1/(err**2+np.median(err)**2)
    def run(ix,n=3):
        X=x[ix,:n];Z=X.T*w[ix]
        return np.linalg.solve(Z@X,Z@y[ix])
    b=run(slice(None));l=run(slice(None),2)
    p=1/(1/R.P+b[1]/2556.75)
    k=-2*p*p*86400/(49*365.25)
    jk=np.array([run(np.arange(len(x))!=i)[2]*k for i in range(len(x))])
    # Leave out entire years for an additional sensitivity test, when identifiable.
    block=np.floor((g.t.to_numpy()-8250)/365.25)
    yr=[run(block!=j)[2]*k for j in np.unique(block) if sum(block!=j)>=5 and len(np.unique(block[block!=j]))>=3]
    G=np.arange(len(x))
    def rms(r):return np.sqrt(np.average(r*r,weights=w))
    return dict(n=len(x),P9500=p,pdot=k*b[2],jack=np.std(jk)*np.sqrt(len(x)-1),lo=min(jk),hi=max(jk),
                yrlo=min(yr,default=np.nan),yrhi=max(yr,default=np.nan),lin=rms(y-x[:,:2]@l),quad=rms(y-x@b),
                span=np.ptp(y),phase0=b[0],phase1=b[1],phase2=b[2])
def summary(g):
    rows=[]
    for (v,npc),w in g.groupby(['target','pcs']):
        for label,sel in [('all',w),('near_half',w.assign(shift=(w['shift']+.25)%.5-.25))]:
            rows.append(dict(target=v,pcs=npc,model=label,**fit(sel,v)))
    return pd.DataFrame(rows)
if __name__=='__main__':
    out=[]
    for v in focus[:3]:
        for p in sorted(D.glob(v+'-s*.fits')):free(p,v,out)
        print(v,flush=True)
    g=pd.DataFrame(out).sort_values(['target','pcs','sector'])
    g.to_csv('minima.csv',index=False,float_format='%.10g')
    s=summary(g);s.to_csv('tesstiming.csv',index=False,float_format='%.10g')
    print(s.query('pcs==5').round(6).to_string(index=False))
