"""Independent demodulation in 365.25-day seasons. Initial triage only."""
from common import *
from numba import njit
import time
@njit(cache=True)
def harmonic(t,y,s,p,e):
    v=np.zeros((16,14))
    n0=np.median(s)
    z=((t-e)/p)%1
    # HJD=2455110 is late 2009. Keep consecutive seasons contiguous.
    for j in range(16):
        ia=np.searchsorted(t,5110+j*365.25)
        ib=np.searchsorted(t,5110+(j+1)*365.25)
        n=ib-ia
        if n<25:continue
        yj=y[ia:ib]
        y0=np.median(yj)
        X=np.ones((n,9))
        W0=np.ones(n)
        for i in range(n):
            for k in range(4):
                angle=2*np.pi*z[ia+i]*(k+1)
                X[i,k*2+1]=np.cos(angle);X[i,k*2+2]=np.sin(angle)
            W0[i]=1/(1+(s[ia+i]/max(.006,n0))**2)
        w=W0.copy()
        for loop in range(2):
            M=X.T*w
            T=M@X+.00001*np.eye(9)
            a=np.linalg.solve(T,M@(yj-y0))
            r=yj-y0-X@a
            scale=max(.003,np.median(np.abs(r))*1.4826)
            w=W0*np.minimum(1.,4*scale/np.maximum(np.abs(r),1e-9))
        err=math.sqrt(np.sum(w*r**2)/np.sum(w)*2/max(n-9,1))
        v[j,0]=n;v[j,1]=np.mean(t[ia:ib]);v[j,2]=a[0]+y0;v[j,3]=err
        v[j,4:12]=a[1:]
        v[j,12]=np.linalg.cond(T);v[j,13]=scale
    return v
import math
@njit(cache=True)
def rates(m):
    A=np.hypot(m[:,6],m[:,7])
    q=(m[:,0]>0)&(m[:,12]<70)
    n=np.sum(q)
    if n<6:return np.zeros(17)
    amp=A[q];M=m[q];err=M[:,3]
    x=(M[:,1]-7700)/365.25
    sig=np.maximum(err,.001)
    sn=amp/sig
    med=np.median(amp)
    d=np.argmax(amp);b=np.argmin(amp)
    out=np.zeros(17)
    out[:6]=np.array([float(n),med,np.median(sn),(amp[d]-amp[b])/(amp[d]+1e-8),(amp[d]-amp[b])/np.hypot(sig[d],sig[b]),np.std(M[:,2])])
    # Slope of harmonic strength over the whole time series
    yy=amp-amp.mean();xx=x-x.mean()
    out[6]=np.sum(yy*xx)/np.sqrt(np.sum(xx**2)*np.sum(yy**2)+1e-16)
    out[7]=np.max(amp)
    if np.sum(sn>=2.8)<6:return out
    j=sn>=2.8
    phi=np.arctan2(-M[j,7],M[j,6])/(2*np.pi)
    u=x[j];w=np.minimum(sn[j],60.)
    for k in range(1,len(u)):phi[k]-=np.rint(phi[k]-phi[k-1])
    X=np.ones((len(u),3));X[:,1]=u;X[:,2]=u**2
    Z=(w**2)*X.T
    V=np.linalg.inv(Z@X)
    a=V@(Z@phi)
    r=phi-X@a
    base=X[:,0:2].copy()
    linear=phi-base@np.linalg.solve(Z[:2]@base,Z[:2]@phi)
    out[8]=a[2];out[9]=np.std(r);out[10]=np.std(linear)
    out[11]=abs(a[2])/math.sqrt(V[2,2]*max(.025,np.sum((w*r)**2)/(len(u)-3)))
    out[12]=np.sqrt(np.average((amp-amp.mean())**2))/(med+.0001)
    out[13]=u[-1]-u[0];out[14]=a[1]
    out[15]=np.max(np.abs(r))
    out[16]=np.sum(sn>=2.8)
    return out
def scan(cloud):
    a=catalog()
    b=a[(a.index.str.startswith('OGLE-'+cloud.upper()))&a.P.between(.07,100)]
    rows=[];start=time.time()
    store=np.lib.format.open_memmap(C/(cloud+'_phases.npy'),dtype='f8',mode='w+',shape=(len(b),16,14))
    for i,r in enumerate(b.itertuples()):
        t,y,s=series(r.Index)
        if len(t)<150:continue
        v=harmonic(t,y,s,r.P,r.E)
        store[i]=v
        z=rates(v)
        rows.append([r.Index,i,len(t),-r.P**2*z[8]*86400/365.25,*z])
        if i%5000==0:print(i,time.time()-start,flush=True)
    cols='name index n pdot seasons amp snr drop diff_snr levels trend amax quadratic rms baseline significance asym span df mx used'.split()
    g=pd.DataFrame(rows,columns=cols);g.to_csv(C/(cloud+'_rates.csv'),index=False,float_format='%.10g')
if __name__=='__main__':
    for k in ('smc','lmc'):scan(k)
