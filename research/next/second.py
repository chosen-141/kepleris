"""Search residual brightness for periodic variability not tied to the main orbit."""
from stars import *
from scipy.fft import rfft,next_fast_len
def sample(n,j):
    t,m,s=curve(n,j)
    if len(t)<100:return
    a=np.median(s);k=(s<3*a+.01)&(abs(m-np.median(m))<1.5)
    t,m,s=t[k],m[k],s[k]
    if len(t)<95 or np.ptp(t)<60:return
    w=1/(a*a+s*s); w/=np.mean(w)
    return t,m,w
def harmonics(t,f,k):
    a=np.exp(2j*np.pi*t[:,None]*f*np.arange(1,k+1))
    return np.column_stack([a.real,a.imag])
def project(t,m,w,f,k=10):
    X=np.column_stack([np.ones(len(t)),harmonics(t,f,k)])
    B=(X.T*w)
    r=m-X@np.linalg.solve(B@X+.04*np.eye(X.shape[1]),B@m)
    return r
def spectrum(t,r,w,F=8):
    # Linear interpolation Fourier grid followed by exact re-evaluation.
    K=6*F
    z=(t-t.min())*K;j=z.astype(int)
    N=next_fast_len(int(j.max()*4)+2,real=True)
    x=np.bincount(j,r*w*(1+j-z),minlength=N)+np.bincount(j+1,r*w*(z-j),minlength=N)
    i=int(N*F/K)
    return K/N,abs(rfft(x))[:i]/np.sinc(np.arange(i)/N)**2
def test(t,r,w,v):
    a=np.exp(2j*np.pi*np.outer(v,t))
    proj=a@(w*r)
    return abs(proj)/np.sqrt(np.sum((w*r)**2)),np.angle(proj)/2/np.pi,2*abs(proj)/w.sum()
def process(n,f):
    a,b=sample(n,3),sample(n,4)
    if a is None or b is None:return []
    t,m,w=a
    if len(t)<220:return []
    r=project(*a,f)
    cap=np.maximum(.025,5*np.median(abs(r)))
    r=np.clip(r,-cap,cap);r-=np.average(r,weights=w)
    u,y,h=b
    s=project(*b,f,k=7)
    ca=max(.025,5*np.median(abs(s)));s=np.clip(s,-ca,ca);s-=np.average(s,weights=h)
    step,xx=spectrum(t,r,w)
    i=np.where((xx[1:-1]>xx[:-2])&(xx[1:-1]>xx[2:])&(xx[1:-1]>4.25*np.linalg.norm(r*w)))[0]+1
    if not len(i):return []
    i=i[np.argsort(-xx[i])[:50]]
    freq=i*step
    harmon=np.arange(-16,17)[:,None]*f+np.arange(-5,6)*1.002738
    d=abs(freq[:,None]-harmon.ravel()).min(1)
    i=i[(d>max(.008,2/np.ptp(t)))&(freq>.06)][:10]
    if not len(i):return []
    v=(i[:,None]+np.arange(-4,5)/4).ravel()*step
    z,phi,A=test(t,r,w,v)
    best=np.argmax(z.reshape(-1,9),axis=1)+9*np.arange(len(i))
    df=np.arange(-9,10)/np.ptp(u)/5
    g=(v[best,None]+df).ravel()
    q,psi,B=test(u,s,h,g)
    res=[]
    for j,k in enumerate(best):
        j0=j*len(df)+q[j*len(df):(j+1)*len(df)].argmax()
        if min(z[k],q[j0])<3.4:continue
        res.append([n,f,len(t),len(u),v[k],g[j0],z[k],q[j0],A[k],B[j0],z[k]*q[j0]])
    return res
if __name__=='__main__':
    f='gd'
    x=diag(f,3);a=x[(x.band=='I')&(x.n0>=220)].set_index('name').join(cat(f))
    a=a[(a.P>.1)&(a.P<100)].copy()
    print('starting',len(a),flush=True)
    rows=[]
    for j,b in enumerate(a.itertuples()):
        rows.extend(process(b.Index,1/b.P))
        if j%500==0:print(j,len(rows),flush=True)
    d=pd.DataFrame(rows,columns='name f n3 n4 g3 g4 s3 s4 a3 a4 rank'.split()).sort_values('rank',ascending=False)
    d.to_csv(V/'residuals.csv',index=False)
    c=d.drop_duplicates('name').head(200).set_index('name')
    c=c.join(extra(f,set(c.index)))
    c.to_csv('second.csv',float_format='%.8g')
    print(c.head(12).round(4).to_string())
