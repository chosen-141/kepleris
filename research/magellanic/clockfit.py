"""Fit phase-polynomial models by variable projection with season offsets."""
from common import *
from phase import harmonic,rates
from scipy.optimize import minimize,minimize_scalar
from secondary import basis,delta
H=8
def season(t):return np.clip(((t-5110)/365.25).astype(int),0,15)
def prepared(name,band='4I',select=None):
    t,y,s=series(name,band)
    if select is not None:
        j=select(t);t,y,s=t[j],y[j],s[j]
    return t,y,s
def center(x,w,g):
    den=np.maximum(1.e-15,np.bincount(g,w))
    if x.ndim==1:return x-(np.bincount(g,w*x)/den)[g]
    return x-np.array([np.bincount(g,w*b)/den for b in x.T]).T[g]
def weights(t,s):
    g=season(t)
    w=1/(s**2+max(.006,np.median(s)*.8)**2)
    w/=np.mean(w)
    return w/np.maximum(1,np.bincount(g,w)/160)[g]
def ph(t,R,d):
    x=(t-7700.)/(365.25*7)
    return (t-R.E)/R.P+np.polynomial.polynomial.polyval(x,np.r_[0,d])
def rate(R,d):
    p=1/(1/R.P+d[0]/(365.25*7))
    return p, -2*d[1]*p*p*86400/(49*365.25) if len(d)>1 else 0.
def init(R,S):
    return np.array([S.df*3.5,S.quadratic*24.5])
def early(R,data):
    T=harmonic(*data,R.P,R.E);v=rates(T)
    return np.array([v[14]*3.5,v[8]*24.5])
def offset(data,R,d,nh=H,it=3):
    t,y,s=data
    ns=np.arange(1,nh+1)
    g=season(t)
    w0=weights(t,s);w=w0.copy()
    z=(t-R.E)/R.P
    x=(t-7700.)/(365.25*7)
    Z=x[:,None]**np.arange(1,len(d)+1)
    def evaluate(b,raw=False):
        X=basis(z+Z@b,1.,ns)
        A=center(X,w,g)
        B=A.T*w
        v=np.linalg.solve(B@A+1e-7*np.eye(nh*2),B@Y)
        r=Y-A@v
        loss=(w*r)@r
        if raw:return loss,v,r
        der=X@np.r_[ns*v[nh:],-ns*v[:nh]]*(2*np.pi)
        return loss,-2*((w*r*der)@Z)
    for l in range(it):
        Y=center(y,w,g)
        result=minimize(evaluate,d,method='L-BFGS-B',jac=True,options=dict(ftol=1e-12,gtol=1e-7,maxiter=45,maxls=26),bounds=list(zip(d-.08,d+.08)))
        d=result.x
        loss,v,r=evaluate(d,True)
        if l<it-1:
            sig=max(.004,np.median(abs(r))*1.4826)
            w=w0*np.minimum(1,4*sig/np.maximum(abs(r),1e-8))
    return d,v,np.sqrt(loss/w.sum())
def linear(data,R):
    t,y,s=data
    g=season(t);w=weights(t,s);z=(t-R.E)/R.P
    x=(t-7700.)/(365.25*7)
    # wide grid at second harmonic, using a two-sided complex period scan
    f=np.arange(-1.6,1.601,.025)
    a=w*center(y,w,g)*np.exp(4j*np.pi*z)
    z=abs(np.exp(4j*np.pi*np.outer(f,x))@a)
    choice=[0.]
    for _ in range(3):
        i=z.argmax();choice.append(f[i]);z[abs(f-f[i])<.14]=0
    return min((offset(data,R,np.array([b]),it=2) for b in choice),key=lambda x:x[2])
def apply(t,R,m):
    d,v=m[:2]
    return basis(ph(t,R,d),1.,range(1,len(v)//2+1))@v
def predict(D,R,m):
    t,y,s=D
    w=weights(t,s)
    g=season(t)
    r=center(y-apply(t,R,m),w,g)
    return np.sqrt(np.average(r*r,weights=w))
def single(R):
    name=R.Index
    D=prepared(name)
    pre=prepared(name,select=lambda t:t<9000)
    post=prepared(name,select=lambda t:t>=9000)
    V=prepared(name,'4V')
    q=offset(D,R,init(R,R));l=linear(D,R)
    c=offset(D,R,np.r_[q[0],0.])
    p,pd=rate(R,q[0])
    result=dict(name=name,n=len(D[0]),P7=p,pdot=pd,linear=l[2],quad=q[2],cubic=c[2],d1=q[0][0],d2=q[0][1],d3=c[0][2],start=D[0][0],end=D[0][-1])
    if len(post[0])>50 and len(pre[0])>=350:
        start=early(R,pre)
        qe=offset(pre,R,start)
        le=linear(pre,R)
        result.update(pre_n=len(pre[0]),late_n=len(post[0]),pdot_pre=rate(R,qe[0])[1],pre_lin=le[2],pre_quad=qe[2],late_lin=predict(post,R,le),late_quad=predict(post,R,qe),late_zero=predict(post,R,(np.zeros(1),np.zeros(2))),pre_d1=qe[0][0],pre_d2=qe[0][1])
    if len(V[0])>60 and np.ptp(V[0])>3000:
        v=offset(V,R,q[0],nh=min(6,len(V[0])//30))
        vl=offset(V,R,l[0],nh=min(6,len(V[0])//30))
        result.update(Vn=len(V[0]),pdot_v=rate(R,v[0])[1],v_lin=vl[2],v_quad=v[2])
    return result
def chosen():
    a=merged('rates')
    b=a.query('snr>5 and span>9 and rms<.055 and used>=8').nlargest(60,'significance')
    k=a.query('span>9 and snr>7 and used>=8 and rms<.04 and significance>8 and pdot<0')
    return pd.concat([b,k.assign(speed=-k.pdot/k.P).nlargest(20,'speed')]).loc[lambda g:~g.index.duplicated()]
if __name__=='__main__':
    r=[]
    for i,R in enumerate(chosen().itertuples()):
        m=single(R)
        print(i,m['name'],*[round(m.get(x,np.nan),5) for x in ['pdot','pdot_pre','pdot_v','linear','quad','cubic','late_lin','late_quad']],flush=True)
        r.append(m)
        pd.DataFrame(r).to_csv(C/'clock.csv',index=False,float_format='%.12g')
