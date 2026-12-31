"""Fixed-width grid verification, with two-day block resampling."""
from smctest import *
from scipy.optimize import least_squares
def windows(n):
    star=catalog().loc[code(n)]
    for f in sorted(V.glob(n+'-s*.npz')):
        s=int(f.stem.split('-s')[1])
        if n.startswith('L') and (n,s)not in approved():continue
        d=np.load(f);t,Y,err=d['t'],d['Y'].astype(float),d['s']
        a=((t-star.E)/star.P)%1
        yield s,t,a,Y,err
def measurement(ar,n,grp,wid,ap,rng):
    t,x,y,w=ar[:,[0,1,2+ap,6+ap]].T
    j=np.unique(np.floor(t/2),return_inverse=True)[1]
    b=np.rint(x*500).astype(int)%500
    i=j*500+b
    def counts(h):return np.bincount(i,h,minlength=(max(j)+1)*500).reshape(-1,500)
    W=counts(w);Y=counts(w*y)
    # Independent branch windows. Restrict the baseline to each half.
    phi=np.arange(500)/500
    samp=rng.multinomial(len(W),np.full(len(W),1/len(W)),size=2000)
    S=np.vstack([np.ones(len(W)),samp])
    signals=[]
    for k,(center,low,high) in enumerate([(0,-.095,.095),(.37,.21,.55)if n=='L14013'else(.5,.32,.68)]):
        g=abs(delta(phi,center))<(.18 if k==0 else .22)
        if n=='L14013':g=abs(delta(phi,.0 if k==0 else .37))<(.15 if k==0 else .20)
        loc=np.arange(low,high+.0001,.001)
        X=np.exp(-.5*(delta(phi[g,None],loc[None,:])/wid)**2)
        d=W[:,g];z=Y[:,g]
        q=S@d.sum(1);l=S@z.sum(1)
        h=S@(d@X);v=S@(d@(X*X))-h**2/q[:,None]
        u=S@(z@X)-h*(l/q)[:,None]
        f=u/np.sqrt(v)
        m=loc[np.argmax(f,axis=1)]
        signals.append(m)
    r=signals[1]-signals[0]
    return dict(name=n,epoch=grp,width=wid,ap=ap,n=len(x),time=np.average(t,weights=w),blocks=len(W),p=signals[0][0],q=signals[1][0],gap=r[0],**dict(zip(['p025','p16','p50','p84','p975'],np.quantile(r[1:],[.025,.16,.5,.84,.975]))))
def contrast(n):
    sols=pd.read_csv('../priority/photometry.csv')
    for s,t,a,Y,err in windows(n):
        if t.min()<10457:continue
        for train in ['pre','good']:
            for k in [2,3]:
                X=[]
                for st in ['free','fixed']:
                    z=sols[(sols.name==code(n))&(sols.subset==train)&(sols.k==k)&(sols.model==st)].iloc[0]
                    g=np.exp(-.5*abs(delta(a[:,None],phases(t,z))/[z.wp,z.wq])**k)
                    x=g@[1,z.dq/z.dp];x-=x.mean()
                    X.append(x/np.linalg.norm(x))
                h=X[0]-X[1]
                for j in range(4):
                    v=h*Y[:,j]/err[j]
                    m=np.unique((t//2).astype(int),return_inverse=True)[1]
                    yield [n,s,train,k,j,v.sum(),np.sum(np.bincount(m,weights=v)**2),len(set(m))]
def run():
    rng=np.random.default_rng(8326);r=[];contr=[]
    for n in targets+['L14013','L07352']:
        if n in targets:contr.extend(contrast(n))
        data=np.vstack([np.column_stack([t,a,Y,np.tile(1/err**2,(len(t),1))])for s,t,a,Y,err in windows(n)])
        t=data[:,0]
        for label,mask in [('late',t>10457),('mid',(t>=9650)&(t<10457)),('early',t<9300)]:
            for w,j in [(.024,0),(.019,0),(.032,0),(.024,1),(.024,2),(.024,3)]:
                g=measurement(data[mask],n,label,w,j,rng);r.append(g)
                if j==0 and w==.024:print(n,label,*[round(g[u],4) for u in ['gap','p025','p16','p84','p975']],flush=True)
        pd.DataFrame(r).to_csv('grid.csv',index=False,float_format='%.8g')
        pd.DataFrame(contr,columns='name sector training k ap contrast second_moment blocks'.split()).to_csv('contrast.csv',index=False,float_format='%.7g')
if __name__=='__main__':run()
