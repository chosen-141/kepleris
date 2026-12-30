"""A TESS-only estimate. No OGLE temporal information except the catalogue reference period."""
from space import *
from scipy.optimize import minimize
H=4
DAY=1400.
def compress(v,npc=5):
    pack=[]
    for p in sorted(D.glob(v+'-s*.fits')):
        t,A,r,dx,dy=getfits(p)
        if len(t)<120:continue
        w=A[:,r>2.8]
        w=np.clip(w/np.maximum(.01,medsig(w)), -10.,10.)
        U=w@np.linalg.eigh(w.T@w)[1][:,-10:][:,::-1]
        g=np.cumsum(np.r_[0,np.diff(t)>.8])
        B=np.array([(g==i)*np.ones(len(t)) for i in np.unique(g)]).T
        ap=np.exp(-.5*(r/.74)**2);ap*=ap.sum()/(ap@ap)
        y=remove(orth(np.column_stack((B,U[:,:5]))),A@ap)
        j=abs(y-np.median(y))<7*max(.01,medsig(y))
        if j.sum()<100:continue
        t=t[j];Z=orth(np.column_stack((B[j],U[j,:npc])))
        f=remove(Z,A[j]@ap)
        # Compress integrals of smooth model columns into bins of at most 1/72 cycle.
        _,k=np.unique(((t-t[0])*72/clocks().loc[code(v)].P).astype(int),return_inverse=True)
        n=np.bincount(k)
        sec=int(p.name.split('-s')[-1].split('.')[0])
        pack.append((np.bincount(k,t)/n,n,np.bincount(k,f),np.array([np.bincount(k,z) for z in Z.T]),max(.01,medsig(f)),sec))
    return pack
def nodes(pack,v,a=H):
    R=clocks().loc[code(v)];ns=np.arange(1,a+1);G=[];B=[];T=[]
    for t,n,f,Z,s,k in pack:
        X=basis(t-9500,1/R.P,ns);A=Z@X
        G.append(((X.T*n)@X-A.T@A)/s**2);B.append((X.T@f)/s**2)
        T.append(np.average(t,weights=n))
    return np.array(T),np.array(B),np.array(G)
def seeds(arr,order):
    T,B,G=arr;x=(T-9500)/DAY
    # profile the two real coefficients of harmonic 2 in a broad 2-D chirp grid
    res=[]
    i=1;j=G.shape[1]//2+i
    U=B[:,i]+1j*B[:,j]
    W=(G[:,i,i]-G[:,j,j])/2+1j*G[:,i,j]
    C=(G[:,i,i]+G[:,j,j]).sum()/2
    u=np.arange(-75,76)*.02
    for r in (np.arange(-50,51)*.02 if order==2 else [0.]):
        z=np.exp(4j*np.pi*(u[:,None]*x+r*x*x))
        b=z@U;g=(z*z)@W
        power=((C-g.real)*b.real**2+(C+g.real)*b.imag**2-2*g.imag*b.real*b.imag)/np.maximum(1e-5,C*C-abs(g)**2)
        res.extend((q,l,r) for q,l in zip(power,u))
    best=[]
    for q,l,r in sorted(res,reverse=True):
        if all(np.hypot(l-m[0],r-m[1])>.13 for m in best):best.append([l,r])
        if len(best)>=9:break
    return np.array(best)[:,:order]
def estimate(pack,v,init,a=H):
    R=clocks().loc[code(v)];ns=np.arange(1,a+1)
    t,n,f,Z,s,sec=zip(*pack);time=np.hstack(t)
    w=np.repeat(1/np.array(s)**2,list(map(len,t)))
    N=np.hstack(n)*w;Y=np.hstack(f)*w
    x=(time-9500)/DAY
    P=x[:,None]**np.arange(1,len(init)+1)
    ix=np.cumsum([0]+list(map(len,t)))
    def solve(d,full=False):
        X=basis((time-9500)/R.P+P@d,1,ns)
        V=N[:,None]*X
        for i,z in enumerate(Z):
            sl=slice(ix[i],ix[i+1])
            V[sl]-=(z.T@(z@X[sl]))/s[i]**2
        M=X.T@V
        b=X.T@Y
        beta=np.linalg.solve(M+1e-7*np.eye(2*a),b)
        value=b@beta
        if full:return value,beta
        grad=4*np.pi*((Y-V@beta)*(X@np.r_[ns*beta[a:],-ns*beta[:a]]))@P
        return -value,-grad
    result=minimize(solve,init,method='L-BFGS-B',jac=True,bounds=[(b-.10,b+.10)for b in init],options={'ftol':1.e-12})
    d=result.x
    score,beta=solve(d,True)
    p=1/(1/R.P+d[0]/DAY)
    rate=-2*d[-1]*p*p*365.25*86400/DAY**2 if len(d)>1 else 0.
    return dict(P=p,pdot=rate,score=score,u=d[0],v=d[1] if len(d)>1 else 0.)
def run(v):
    pack=compress(v);arr=nodes(pack,v)
    out=[]
    for order in (1,2):
        starts=np.vstack([seeds(arr,order),np.zeros(order)])
        if order==2:starts=np.vstack([starts,[best['u'],0.]])
        candidates=sorted([estimate(pack,v,d) for d in starts],key=lambda m:-m['score'])
        best=candidates[0];init=np.array([best['u'],best['v']])[:order]
        for rank,b in enumerate(candidates):
            out.append(dict(target=v,order=order,version='grid',test=rank,**b))
        for i,h in enumerate((2,3,5,6)):
            out.append(dict(target=v,order=order,version='harmonic',test=h,**estimate(pack,v,init,h)))
        if order==2:
            for k in range(len(pack)):
                out.append(dict(target=v,order=order,version='delete',test=pack[k][-1],**estimate(pack[:k]+pack[k+1:],v,init)))
            blocks=np.floor((arr[0]-8250)/365.25)
            for k in np.unique(blocks):
                rem=[q for j,q in enumerate(pack)if blocks[j]!=k]
                if len(rem)>4:out.append(dict(target=v,order=order,version='year',test=int(k),**estimate(rem,v,init)))
        print(v,order,best,flush=True)
    return out
if __name__=='__main__':
    rows=[]
    for v in focus[:3]:
        rows.extend(run(v));pd.DataFrame(rows).to_csv('independent.csv',index=False,float_format='%.12g')
