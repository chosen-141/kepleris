"""Blind residual fast-folding search after masking known KOIs."""
import numpy as np,pandas as pd,sys,ctypes as C,time
from pathlib import Path
from astropy.io import fits
from scipy.ndimage import median_filter
from scipy.signal import find_peaks
out=Path(__file__).parent
step=0.02043365
def fftsearch(x,w,lib,lo=25,hi=1566):
    if len(x)!=len(w) or not (6<=lo<=hi<len(x)):
        raise ValueError("Require two equal series and 6 <= min bins <= max bins < sample count")
    func=C.CDLL(str(lib.resolve())).fold
    func.argtypes=[C.c_int,C.c_int,C.c_int,C.c_void_p,C.c_void_p,C.c_void_p]
    func.restype=C.c_int
    n=len(x)
    arr=np.zeros((int(2*n*(np.log(hi/lo)+1)),7))
    v=np.ascontiguousarray(x,'f')
    u=np.ascontiguousarray(w,'f')
    k=func(n,lo,hi,*[z.ctypes.data_as(C.c_void_p) for z in (v,u,arr)])
    return arr[:k]
def clean(files,kois,window=1.5,winsor=False):
    stacks=[]
    for fn in files:
        with fits.open(fn,memmap=False) as h:
            data=h[1].data
            t,y,a=[data[col].astype(float) for col in ('TIME','PDCSAP_FLUX','SAP_FLUX')]
            use=(data['SAP_QUALITY']==0)&np.isfinite(t+y+a)
            for r in kois.itertuples():
                if np.isfinite(r.koi_duration+r.koi_period+r.koi_time0bk):
                    use &= abs((t-r.koi_time0bk+.5*r.koi_period)%r.koi_period-.5*r.koi_period)>max(.055,1.05*r.koi_duration/24)
            t,y,a=t[use],y[use],a[use]
            if len(t)<100: continue
            # Centre a local median on each timestamp, including near gaps.
            stack=[]
            for f in [y,a]:
                f=1e6*(f/np.median(f)-1)
                base=pd.Series(f,index=pd.to_timedelta(t,unit='D')).rolling(pd.Timedelta(days=window),center=True,min_periods=15).median().values
                stack.append(f-base)
            stacks.append(np.array([t,*stack,np.full(len(t),h[0].header['QUARTER'])]))
    t,y,a,q=np.hstack(stacks)
    sigma=1.4826*np.nanmedian(abs(y))
    if winsor: y=np.clip(y,-5.99*sigma,5.99*sigma)
    ok=np.isfinite(y+a)&(abs(y)<6*sigma)
    return t[ok],y[ok],a[ok],q[ok],sigma
def run(root,k,files,kois,lib,prepared=None):
    t,y,a,q,sigma=clean(files,kois) if prepared is None else prepared
    ix=np.rint((t-t.min())/step).astype(int)
    x=np.bincount(ix,weights=(y-y.mean())/sigma)
    w=np.bincount(ix)
    b=fftsearch(x,w,lib)
    rows=[]
    for col,sign in [(1,1),(4,-1)]:
        pk=find_peaks(b[:,col])[0]
        prior=[]
        for i in pk[np.argsort(-b[pk,col])]:
            p=b[i,0]*step
            if any(abs(1-p/pp)<.002 for pp in prior):continue
            prior.append(p)
            epoch=t.min()+step*b[i,col+1]
            duration=b[i,col+2]*step
            phase=(t-epoch)/p
            n=np.rint(phase)
            dt=abs(phase-n)*p
            m=dt<duration/2
            v=(dt>duration*.8)&(dt<duration*1.8)
            ev=pd.DataFrame(dict(n=n,y=y*sign,a=a*sign,q=q))
            inside=ev[m].groupby('n').mean()
            outside=ev[v].groupby('n').mean()
            f=(outside-inside).dropna()
            dep=f.y.mean()
            se=f.y.sem()
            odd=f.loc[f.index%2==1,'y']
            even=f.loc[f.index%2==0,'y']
            oe=(odd.mean()-even.mean())/np.hypot(odd.sem(),even.sem())
            early=f.y[f.index<np.median(f.index)].mean()
            late=f.y[f.index>=np.median(f.index)].mean()
            rows.append([k,len(files),len(y),len(b),sigma,sign,len(prior),p,epoch,duration*24,b[i,col],len(f),dep,se,dep/se,f.a.mean(),early,late,oe,(f.y>0).mean()])
            if len(prior)>=10:break
    return pd.DataFrame(rows,columns='kic files samples trials scatter_ppm sign rank period epoch hours score events depth_ppm sem_ppm ratio sap_ppm early_ppm late_ppm odd_even positive'.split())
if __name__=='__main__':
    root=Path(sys.argv[1])
    fast='--short' in sys.argv
    if fast:sys.argv.remove('--short')
    suffix='quick' if fast else 'corrected'
    d=pd.read_csv(root/'koi.csv',low_memory=False)
    files=pd.read_csv(out/'systems.csv')
    files['kic']=files.file.str[4:13].astype(int)
    for k,group in list(files.groupby('kic',sort=False))[slice(*map(int,sys.argv[2:])) if len(sys.argv)>2 else slice(None)]:
        dest=root/f'{k}.{suffix}'
        paths=[root/f for f in group.file if (root/f).exists()]
        if len(paths)<14:continue
        if dest.exists() and pd.read_csv(dest).files.iloc[0]==len(paths):continue
        start=time.time()
        stars=d[d.kepid==k]
        prepared=clean(paths,stars,.6,True) if fast else None
        a=run(root,k,paths,stars,root/'fold.so',prepared)
        a.to_csv(dest,index=False)
        print(k,len(paths),time.time()-start,a.iloc[0][['period','score','ratio']].values,flush=True)
    if len(sys.argv)==2:
        paths=[root/f'{k}.{suffix}' for k in sorted(files.kic.unique())]
        pd.concat([pd.read_csv(fn) for fn in paths]).to_csv(out/('quick.csv' if fast else 'peaks.csv'),index=False,float_format='%.10g')
