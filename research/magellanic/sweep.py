"""Residual frequency search. Only the discovery interval enters the Fourier grid."""
from common import *
from scipy.fft import rfft
from numba import njit
import math,time
L=131072
DT=1/16
BASE=DT*L
LOW=math.ceil(.05*BASE)
HIGH=math.ceil(4*BASE)
K=8
@njit(cache=True)
def fold(t,y,s,p,epoch):
    # Robust additive template in magnitudes. Remove season means separately.
    n=len(t)
    z=((t-epoch)/p)%1
    j=np.minimum(np.maximum(((t-5100)/365.25).astype(np.int64),0),15)
    g=np.median(s)
    wt=(g*g+.008**2)/(s*s+.008**2+g*g*.4)
    wt=np.minimum(wt,2.)
    B=max(24,min(200,int(n/9)))
    a=z*B
    u=(a+.5).astype(np.int64)%B
    phi=np.zeros(B);levels=np.zeros(16)
    F=y-np.median(y)
    # Initial phase-bin median, avoid depressing genuine secondary eclipses.
    ix=np.argsort(u)
    i=0
    while i<n:
        k=i+1
        while k<n and u[ix[k]]==u[ix[i]]:k+=1
        phi[u[ix[i]]]=np.median(F[ix[i:k]])
        i=k
    peak=np.max(phi)-np.min(phi)
    res=F-phi[u]
    for loop in range(3):
        sig=max(.003,np.median(np.abs(res))*1.4826)
        w=wt*np.minimum(1.,3.5*sig/np.maximum(np.abs(res),1e-7))
        b=np.bincount(j,(F-phi[u])*w,minlength=16)
        levels=b/(np.bincount(j,w,minlength=16)+.1)
        b=np.bincount(u,(F-levels[j])*w,minlength=B)
        phi=b/(np.bincount(u,w,minlength=B)+.01)
        left=a.astype(np.int64)%B
        d=a-np.floor(a)
        res=F-levels[j]-phi[left]*(1-d)-phi[(left+1)%B]*d
    return res,wt,sig,peak
@njit(cache=True)
def grid(t,y,w,sig):
    f=np.zeros(L,dtype=np.float32)
    y=np.clip(y,-5.0*sig,5.0*sig)*w
    y-=y.mean()
    norm=math.sqrt(y@y)
    if norm<1e-8:return f
    for i in range(len(y)):
        a=(t[i]-5100.)/DT
        j=int(a)
        d=a-j
        scale=y[i]/norm/6
        f[j-1]+=scale*(1-d)**3
        f[j]+=scale*(4-6*d*d+3*d**3)
        f[j+1]+=scale*(1+3*d+3*d*d-3*d**3)
        f[j+2]+=scale*d**3
    return f
@njit(cache=True)
def peaks(power,p):
    # Mask the published carrier, sidereal aliases and the strongest side lobes.
    for d in range(-4,5):
        for h in range(-50,51):
            f=d*1.0027379+h/p
            k=round(f*BASE)-LOW
            if -20<k<len(power)+20:
                for i in range(max(0,k-12),min(len(power),k+13)):power[i]=0.
    a=np.zeros((K,2))
    for j in range(K):
        imax=np.argmax(power)
        a[j,0]=(LOW+imax)/BASE
        a[j,1]=power[imax]
        if imax>0 and imax<len(power)-1:
            l,m,r=power[imax-1],power[imax],power[imax+1]
            if 2*m>l+r:a[j,0]+=.5*(r-l)/(2*m-l-r)/BASE
        for d in range(-4,5):
            for sign in [-1,1]:
                k=round((d*1.0027379+sign*a[j,0])*BASE)-LOW
                if -36<k<len(power)+36:
                    for i in range(max(0,k-34),min(len(power),k+35)):power[i]=0.
    return a
def fourier(t,y,s,p,e):
    r,w,sig,amp=fold(t,y,s,p,e)
    x=np.abs(rfft(grid(t,r,w,sig),workers=1)[LOW:HIGH])
    x*=corr
    q=peaks(x,p)
    return sig,amp,q
corr=np.sinc(np.arange(LOW,HIGH)/L)**(-4)
def run(cloud):
    base=catalog()
    v=base[base.index.str.startswith('OGLE-'+cloud.upper())]
    outfile=C/(cloud+'_peaks.csv')
    done=set(pd.read_csv(outfile).name) if outfile.exists() else set()
    n=len(done);start=time.time()
    with open(outfile,'a') as h:
        if not done:print('name,n,noise,amp,'+','.join('f%d,z%d'%(i,i) for i in range(K)),file=h)
        for item in v.itertuples():
            if item.Index in done or not .1<=item.P<=200:continue
            t,y,s=series(item.Index)
            k=np.searchsorted(t,9000.)
            if k<300 or t[k-1]-t[0]<1800:continue
            noise,amp,q=fourier(t[:k],y[:k],s[:k],item.P,item.E)
            print('%s,%d,'%(item.Index,k)+','.join('%.10g'%x for x in np.r_[noise,amp,q.ravel()]),file=h)
            n+=1
            if n%2000==0:h.flush();print(cloud,n,round(time.time()-start,2),flush=True)
if __name__=='__main__':
    for c in ['smc','lmc']:run(c)
