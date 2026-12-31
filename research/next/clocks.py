"""Multi-frequency analysis for residual signals. Track harmonics and spatial coincidences."""
from detest import *
from scipy.optimize import minimize_scalar
def components(n):
    for j in (3,4):
        t,m,w=sample(n,j)
        y=1-10**(-.4*(m-np.median(m)))
        yield 'I'+str(j),t,y,w
    for j,d in sectors(n):
        yield 's'+str(j),d['t'],d['Y'][:,0].astype(float),np.ones(len(d['t']))
def X(t,f,g):
    return np.column_stack([np.ones(len(t)),harmonics(t-8000,f,10),harmonics(t-8000,g/2,10)])
def per(r):
    n=r.Index;f=r.f;g=r.best
    a=list(components(n))
    # Estimate a shared photometric frequency from the local coherence peak, keeping the catalogue clock fixed.
    terms=[]
    for label,t,y,w in a:
        z=project(t,y,w,f)
        h=np.sum(z*w*np.exp(2j*np.pi*g*(t-8000)))
        terms.append([np.average(t,weights=w),np.angle(h),min(1.,abs(h)/(np.linalg.norm(z*w)*6))])
    t0,ph,wt=np.array(terms).T
    def opt(h):
        return -abs(np.sum(wt*np.exp(1j*(ph+2*np.pi*h*(t0-8000)))))
    h=minimize_scalar(opt,bounds=(-.00007,.00007),method='bounded',options={'xatol':1.e-10}).x
    g+=h
    tab=[];fold=[]
    for label,t,y,w in a:
        mat=X(t,f,g);w0=w.copy()
        for j in range(3):
            L=mat.T*w
            M=np.linalg.pinv(L@mat)@L
            b=M@y
            err=y-mat@b
            w=w0*np.minimum(1.,5*np.median(abs(err))/np.maximum(abs(err),1.e-8))
        group=np.unique((t//2).astype(int),return_inverse=True)[1]
        for i in [0,1]:
            offset=1+20*i
            other=y-(mat@b-mat[:,offset:offset+20]@b[offset:offset+20])
            V=b[offset:offset+20].reshape(2,10)
            amp=np.linalg.norm(V,axis=0)
            cov=np.array([np.bincount(group,weights=q*err) for q in M[offset:offset+20]])
            sig=np.sqrt((cov.reshape(2,10,-1)**2).sum((0,2))/2)
            phase=np.angle(V[0,1]+1j*V[1,1])/2/np.pi
            tab.append([n,label,i,len(t),t.mean(),f,g,h,phase,amp[1],sig[1],amp[0]/amp[1],amp[3]/amp[1],amp[5]/amp[1],amp[0]/sig[0],amp[3]/sig[3],amp[5]/sig[5],np.std(err)])
            j=np.rint(((t-8000)*(f if i==0 else g/2))*100).astype(int)%100
            fold.append([label,i,j,other/amp[1],np.clip(w/np.mean(w),0,2)])
    for side in [0,1]:
        for kind in ['I','s']:
            z=[q[2:]for q in fold if q[0][0]==kind and q[1]==side]
            j,y,w=map(np.concatenate,zip(*z))
            for i in range(100):
                k=j==i
                if sum(k):yield [n,side,kind,i/100,int(sum(k)),np.average(y[k],weights=w[k]),np.std(y[k])/sum(k)**.5],None
    for e in tab:yield None,e
def run():
    s=[];p=[]
    for r in pd.read_csv('diskchecks.csv',index_col=0).itertuples():
        if r.Index[-6:]not in '001749 000259 007178 007443 004685 010263'.split():continue
        for a,b in per(r):
            if a:s.append(a)
            if b:p.append(b)
    d=pd.DataFrame(p,columns='name obs arm n time f g refine phi A err sub double triple snsub sndouble sntriple scatter'.split())
    d.to_csv('clocks.csv',index=False,float_format='%.10g')
    e=pd.DataFrame(s,columns='name arm kind phase n loss se'.split())
    e.to_csv('profiles.csv',index=False,float_format='%.6g')
    print(d[(d.arm==1)&(d.obs.str.startswith('s'))].groupby('name')['g phi A sub double triple snsub sndouble sntriple'.split()].median().round(4).to_string())
if __name__=='__main__':run()
