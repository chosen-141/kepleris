"""Predict additional frequencies in observations held back from each search."""
from common import *
from sweep import fold
from inventory import xyz
from scipy.spatial import cKDTree
from scipy.optimize import minimize_scalar
from functools import lru_cache
@lru_cache(None)
def tree():
    a=catalog()
    return cKDTree(xyz(a.ra,a.dec))
def near(name,arc=120):
    a=catalog();r=a.loc[name]
    v=xyz(r.ra,r.dec)
    ix=tree().query_ball_point(v,arc/206264.806)
    d=np.linalg.norm(v-xyz(a.ra.iloc[ix],a.dec.iloc[ix]),axis=1)*206264.806
    return a.iloc[ix].assign(dist=d).drop(name).sort_values('dist')
def distance(f,p):
    # minimum mismatch of a Fourier peak with a carrier harmonic incl. daily sidelobes
    z=f+np.arange(-6,7)[:,None]*np.array([1.0027379,1.,.9972621])
    return np.min(abs(z-np.rint(z*p)/p))
def contamination(name,f):
    u=near(name)
    if not len(u):return 999,'',999
    freqs=np.arange(1.,17.)/u.P.to_numpy()[:,None]
    dev=np.min(abs(freqs-f),axis=1)
    i=dev.argmin()
    return dev[i],u.index[i],u.dist.iloc[i]
def split(name,sample):
    r=catalog().loc[name]
    t,y,s=series(name,'4I' if sample in ['train','late','early','middle'] else sample)
    if sample in ['train','late','early','middle']:
        j={'train':t<9000,'late':t>=9000,'early':t<6900,'middle':(t>=6900)&(t<9000)}[sample]
        t,y,s=t[j],y[j],s[j]
    if len(t)<50:return
    R,w,sig,_=fold(t,y,s,r.P,r.E)
    # phase-binned carrier model fitted separately in each data set
    R=np.clip(R,-6*sig,6*sig)
    return t-7300,R-np.average(R,weights=w),w
def basis(t,f,ns):
    a=(2*np.pi*f)*t[:,None]*np.array(ns)
    return np.column_stack((np.cos(a),np.sin(a)))
def solve(t,r,w,f,ns):
    X=basis(t,f,ns)
    Z=X.T*w
    b=np.linalg.solve(Z@X+np.eye(X.shape[1])*1.e-6,Z@r)
    model=X@b
    return b,model
def refine(tr,f):
    t,r,w=tr
    def obj(d):
        b,v=solve(t,r,w,f+d,[1])
        return -np.sum(w*v**2)
    x=minimize_scalar(obj,bounds=(-.000205,.000205),method='bounded',options={'xatol':3e-9})
    return f+x.x
def project(d,f):
    if d is None:return [np.nan]*4
    t,r,w=d
    phi=2*np.pi*t*f
    b,y=solve(t,r,w,f,[1])
    amp=np.hypot(*b)
    score=np.dot(w*r,np.exp(-1j*phi))/np.linalg.norm(w*r)
    return [len(t),amp,np.arctan2(-b[1],b[0])/2/np.pi,abs(score)]
def delta(p,q):return (p-q+.5)%1-.5
def test(s,f,p):
    n,a,u,z=project(s,f)
    return n,a,delta(u,p),z,z*np.cos(2*np.pi*(u-p))
def search():
    a=merged('peaks')
    z=a[(a.z0>=5.25)|a.note.str.contains('double eclipsing')].copy()
    print('testing',len(z),flush=True)
    rows=[]
    samples=['early','middle','late','4V','3I','3V']
    for i,g in enumerate(z.itertuples()):
        name=g.Index
        d=split(name,'train')
        f=refine(d,g.f0)
        _,amp,p,score=project(d,f)
        rates=[test(split(name,s),f,p) for s in samples]
        tr,r,w=d
        # tests of extra harmonics and an alternating profile in the discovery interval
        b,m=solve(tr,r,w,f/2,[2,4,6,8])
        phis=np.arange(512)/512.
        model=basis(phis,1,[2,4,6,8])@b
        frac=np.linalg.norm(b[[1,2,3,5,6,7]])/np.linalg.norm(b[[0,4]])
        alt=max(project((tr,r-m,w),f*h/2)[-1] for h in [1,3,5,7])
        asym=(model.max()+model.min())/np.ptp(model)
        rows.append([name,f,amp,p,score,f*g.P,frac,alt,asym,distance(f,g.P),*contamination(name,f),*np.ravel(rates)])
        if i%500==0:print(i,flush=True)
    cols='name f amp2 phi score ratio shape odd skew alias near_df neighbor arc'.split()+[s+'_'+k for s in samples for k in ('n','am','ph','z','proj')]
    df=pd.DataFrame(rows,columns=cols)
    df.to_csv(C/'extra.csv',index=False,float_format='%.10g')
if __name__=='__main__':search()
