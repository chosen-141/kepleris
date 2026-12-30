"""OGLE-II 1997–2000 baseline and period estimators using no phase connection."""
from shape import *
from scipy.optimize import minimize_scalar
import gzip,tarfile,io
def archive(band='Idia'):
    with tarfile.open(D/'sc5phot.tar','r:')as z:
        data=z.extractfile('phot/'+band+'/OGLE005115.43-730938.7.dat'+(''if band=='Idia' else '.gz')).read()
    t,y,s=np.loadtxt(io.BytesIO(data if band=='Idia' else gzip.decompress(data)),usecols=(0,1,2)).T
    q=(y>10)&(y<18)&(s>0)&(s<.3)
    return t[q]-2450000,y[q],s[q]
def periodic(Da,p0,bw,nh,details=False):
    t,y,s=Da;t0=np.mean(t)
    w=1/(np.maximum(s,.004)**2+np.median(s)**2)
    w/=w.mean()
    ns=range(1,nh+1)
    def model(p):
        X=np.column_stack((np.ones(len(t)),basis(t-t0,1/p,ns)))
        Z=X.T*w
        b=np.linalg.solve(Z@X+1.e-6*np.eye(1+nh*2),Z@y)
        return y-X@b,b
    def f(p):
        r,_=model(p)
        return (w*r)@r
    grid=np.linspace(p0-bw,p0+bw,81)
    p=grid[np.argmin([f(r)for r in grid])]
    for _ in range(3):
        p=minimize_scalar(f,bounds=(p-bw/20,p+bw/20),method='bounded',options={'xatol':1e-10}).x
        r,b=model(p)
        w*=np.minimum(1,4*max(.005,np.median(abs(r))*1.48)/np.maximum(abs(r),1e-7))
    r,b=model(p)
    h=p**2/np.ptp(t)*.0002
    k=(f(p+h)+f(p-h)-2*f(p))/h**2
    err=np.sqrt(2*f(p)/max(k,1e-14)/(len(t)-2*nh-2))
    return p,err,np.sqrt(f(p)/w.sum()),b
def epochP(t,R,d):
    return 1/(1/R.P+(d[0]+2*d[1]*(t-7700)/2556.75)/2556.75)
def old():
    R,d,b=ephem('S09446')
    rows=[]
    for g in ('Idia','I','V','B'):
        t,y,s=archive(g)
        if len(t)<=8:continue
        for h in ([2,3,4,6] if len(t)>60 else [2]):
            p,e,r,coef=periodic((t,y,s),73.,3.,h)
            z=ph(t,R,d)
            delta0=np.arange(1024)/1024.
            W=rotvec(b,delta0)
            X=basis(z,1,range(1,13))
            Y=10**(-.4*(y-np.median(y)));Y-=Y.mean()
            X-=X.mean(axis=0)
            S=(W@(X.T@Y))/np.sqrt(np.sum((W@(X.T@X))*W,axis=1)*(Y@Y))
            j=np.argmax(S)
            rows.append([g,h,len(t),t.min(),t.max(),t.mean(),p,e,r,epochP(t.mean(),R,d),S[0],delta(j/1024,0),S[j]])
    return pd.DataFrame(rows,columns='band nh n start end mean period se rms predicted rho0 shift rho'.split())
def blocks():
    rows=[]
    for v in focus[:4]:
        R,d,b=ephem(v);t,y,s=series(code(v))
        for i,(l,r) in enumerate([(5100,6200),(6200,7300),(7300,9000),(9000,10050),(10050,10800)]):
            j=(t>=l)&(t<r)
            if sum(j)<45:continue
            h=4 if v=='S09446' else 6
            p,e,rms,_=periodic((t[j],y[j],s[j]),R.P,min(R.P*.022,.67*R.P**2/np.ptp(t[j])+.0015*R.P),h)
            rows.append([v,i,h,sum(j),t[j].min(),t[j].max(),t[j].mean(),p,e,rms,epochP(t[j].mean(),R,d)])
    return pd.DataFrame(rows,columns='target segment nh n start end mean period se rms predicted'.split())
if __name__=='__main__':
    a=old();print(a.round(5).to_string(index=False),flush=True);a.to_csv('earliest.csv',index=False,float_format='%.12g')
    b=blocks();b.to_csv('periods.csv',index=False,float_format='%.12g');print(b.round(6).to_string(index=False))
