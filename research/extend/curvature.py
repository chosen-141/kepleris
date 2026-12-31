"""Profile Fourier shape and measure independent local period changes."""
from driftsearch import W,np,pd
from stars import curve
from follow import data
from scipy.optimize import least_squares
import sys
def fit(t,m,s,P,E,start,K=6,fixed=False):
    center=(t.min()+t.max())/2
    scale=np.ptp(t)/2
    x=(t-center)/scale
    L=np.stack([x,x*x],1)[:,:1 if fixed else 2]
    angles=((t-E)/P)%1
    y=m-np.median(m)
    sig=np.median(s)
    weight=1/np.hypot(s,sig)
    h=np.arange(1,K+1)*2*np.pi
    last=None
    def loss(z):
        nonlocal last
        if last is not None and np.array_equal(z,last[0]):return last
        u=(angles-L@z)[:,None]*h
        A=np.cos(u); B=np.sin(u)
        D=np.column_stack([np.ones(len(t)),A,B])
        H=D.T*w
        G=np.linalg.solve(H@D+np.eye(1+2*K)*1.e-7,H)
        beta=G@y
        r=y-D@beta
        deriv=B@(h*beta[1:K+1])-A@(h*beta[K+1:])
        J=L*deriv[:,None]
        J-=D@(G@J)
        last=(z.copy(),r*np.sqrt(w),-np.sqrt(w[:,None])*J,beta,D,r,deriv)
        return last
    z=np.array(start[:L.shape[1]])
    w=weight**2
    for i in range(3):
        last=None
        opt=least_squares(lambda u:loss(u)[1],z,jac=lambda u:loss(u)[2],ftol=1.e-7,max_nfev=16)
        z=opt.x
        _,res,J,beta,D,r,deriv=loss(z)
        mad=np.median(abs(r))*1.4826
        if i!=2:w=weight**2*np.minimum(1.,2.8*max(mad,.5*sig)/(abs(r)+1.e-9))
    group=np.unique(np.floor(t/15),return_inverse=True)[1]
    M=np.linalg.pinv(J)
    influence=np.array([np.bincount(group,k*res) for k in M])
    cov=influence@influence.T
    err=np.sqrt(cov.diagonal())
    period=1/(1/P-z[0]/scale)
    fac=2*period**2/scale**2*86400*365.25
    val=dict(n=len(t),time=center,scale=scale,a=z[0],sa=err[0],period=period,sP=err[0]*period**2/scale,rate=0.,se=0.,b=0.,sb=0.,mad=mad,amp=np.std(D@beta),blocks=max(group)+1,ok=opt.success)
    if not fixed:val.update(rate=fac*z[1],se=fac*err[1],b=z[1],sb=err[1])
    return val,(x,angles,D@beta,r,deriv,w)
def values(n,era):
    if 'BLG' in n and era[0]=='4':return data(n,era[1])
    return curve(n,int(era[0]),era[1])
def prep(n,era):
    t,m,s=values(n,era)
    if len(t)<50:return
    ok=(s<max(.025,3*np.median(s)))&(abs(m-np.median(m))<1.4)
    t,m,s=t[ok],m[ok],s[ok]
    if len(t)<50 or np.ptp(t)<350:return
    return t,m,s
def seed(t,m,s,P,E,extent=1.):
    x=(t-t.min())*2/np.ptp(t)-1
    w=1/np.hypot(s,np.median(s))**2
    y=np.clip(m-np.median(m),-.6,.6)
    h=(y-np.average(y,weights=w))*w*np.exp(4j*np.pi*((t-E)/P))
    a=np.arange(-extent,extent+.01,.04)
    coef=np.exp(-4j*np.pi*np.outer(a,x))@h
    val=a[np.argmax(abs(coef))]
    return [0. if abs(val)<1.e-10 else val,0.]
def tracks(n,r,era,wide=False):
    sample=prep(n,era)
    if sample is None:return
    t,m,s=sample
    src=era==('3I' if 'BLG' in n else '4I')
    if src:ini=[r.linear,r.quad]
    else:ini=seed(t,m,s,r.P,r.E,1.6 if wide else .65)
    if era=='4V':
        driver=prep(n,'4I')
        if driver is not None and not 'BLG' in n:
            t0=driver[0];C=(min(t0)+max(t0))/2
            R=np.ptp(t)/np.ptp(t0)
            ini=[R*(r.linear+2*r.quad*((min(t)+max(t))-2*C)/np.ptp(t0)),r.quad*R**2]
    q,_=fit(*sample,r.P,r.E,ini)
    return q
def run(tag):
    c=pd.read_csv(tag+'_top.csv',index_col=0)
    items=[]
    for i,(n,r) in enumerate(c.iterrows()):
        if tag=='blg3' and i>=75:break
        if tag=='gd3':continue
        for era in (['3I','4I','4V','2I'] if tag=='blg3' else ['4I','4V','3I','2I']):
            ans=tracks(n,r,era)
            if ans:items.append(dict(name=n,era=era,**ans))
        if i%20==0:print(i,len(items),flush=True)
    d=pd.DataFrame(items)
    d.to_csv(tag+'_curves.csv',index=False,float_format='%.12g')
    a=d.pivot(index='name',columns='era',values='rate')
    print(a.reindex(c.index[:18]).round(4).to_string())
if __name__=='__main__':run(sys.argv[1])
