"""Fixed TESS prediction, linear nuisance projection and sector-level randomization."""
from shape import *
from astropy.io import fits
from astropy.wcs import WCS
NPH=512
def medsig(x,axis=0):return 1.4826*np.nanmedian(abs(x-np.nanmedian(x,axis=axis)),axis=axis)
def getfits(p):
    with fits.open(p)as h:
        d=h[1].data;hdr=h[0].header
        t=d['TIME'].astype(float)+7000.-69.184/86400.
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            x,y=WCS(h[2].header).all_world2pix(hdr['RA_OBJ'],hdr['DEC_OBJ'],0)
        A=d['FLUX'].astype(float).reshape(len(t),81)
        j=(d['QUALITY']==0)&np.isfinite(A).all(1)&np.isfinite(t)
    t=t[j];A=A[j];Y,X=np.indices((9,9)).reshape(2,-1)
    if not len(t):return t,A,np.array([]),X,Y
    u=(X-x);v=(Y-y);r=np.hypot(u,v)
    g=np.median(A,axis=1)
    j=(abs(g-np.median(g))<6*max(medsig(g),.05))
    t=t[j];A=A[j];A=A-np.median(A,axis=0)
    return t,A,r,u,v
def remove(Z,M):
    return M-Z@(Z.T@M)
def orth(X):
    U,e,_=np.linalg.svd(X,full_matrices=False)
    return U[:,e>1e-8*e[0]]
def extract(p,v):
    sec=int(p.name.split('-s')[-1].split('.')[0])
    t,A,r,dx,dy=getfits(p)
    R,d,b=ephem(v)
    if len(t)<120:return []
    # Low-rank basis built only outside 2.8 pixels.
    w=A[:,r>2.8]
    w=np.clip(w/np.maximum(.01,medsig(w)), -10.,10.)
    U=w@np.linalg.eigh(w.T@w)[1][:,-10:][:,::-1]
    g=np.cumsum(np.r_[0,np.diff(t)>.8])
    B=np.array([(g==i)*np.ones(len(t)) for i in np.unique(g)]).T
    aperture=np.exp(-.5*(r/.74)**2)
    apertures=np.array([aperture/(aperture@aperture)*aperture.sum(),1.*(r<1.5)]).T
    # Exclude severe central excursions after decorrelation, independent of ephemeris.
    y=remove(orth(np.column_stack((B,U[:,:5]))),A@apertures[:,0])
    j=abs(y-np.median(y))<7*max(.01,medsig(y))
    A=A[j];t=t[j];U=U[j];B=B[j]
    if len(t)<100:return []
    phases=ph(t,R,d)
    X=basis(phases,1,np.arange(1,len(b)//2+1))
    W=rotvec(b,np.arange(NPH)/NPH)
    out=[]
    for nc in (5,2,10):
        Z=orth(np.column_stack((B,U[:,:nc])))
        H=remove(Z,X)
        J=remove(Z,A)
        Gram=H.T@H;cov=H.T@J
        den=np.sum((W@Gram)*W,axis=1)
        if den[0]<1e-8:continue
        spatial=b@cov/den[0]
        for a in range(2 if nc==5 else 1):
            flux=J@apertures[:,a]
            sigma=max(.01,medsig(flux));wt=sigma**-2
            num=W@(cov@apertures[:,a])
            z=num/np.sqrt(den)/sigma
            out.append((dict(target=v,sector=sec,pcs=nc,ap=a,start=t.min(),end=t.max(),n=len(t),noise=sigma,
                         depth=num[0]/den[0],score=z[0],power=den[0]*wt,frac=den[0]/np.sum((X@b)**2),pre=int(t.max()<=R.end),post=int(t.min()>R.end),
                         dx=4.-dx[40],dy=4.-dy[40]),num*wt,den*wt,spatial,dx,dy))
    return out
def summarize(items,v,group,nc,a):
    h,n,d,m,x,y=zip(*items);n=np.array(n);d=np.array(d)
    rng=np.random.default_rng(781514)
    score=n.sum(0)/np.sqrt(d.sum(0))
    depth=n.sum(0)/d.sum(0)
    power=d[:,0].sum()
    grid=np.arange(len(n))
    s=0;flips=0;reps=32768
    for r in range(16):
        ix=rng.integers(NPH,size=(2048,len(n)))
        rand=n[grid,ix].sum(1)/np.sqrt(d[grid,ix].sum(1))
        s+=sum(rand>=score[0])
        flips+=sum(((rng.integers(2,size=ix.shape)*2-1)@n[:,0])>=n[:,0].sum()-1e-9)
    loo=(n[:,0].sum()-n[:,0])/(d[:,0].sum()-d[:,0]) if len(h)>1 else np.array([np.nan])
    j0=np.arange(-NPH//12,NPH//12+1)
    return dict(target=v,group=group,pcs=nc,ap=a,sectors=len(n),n=sum(q['n'] for q in h),positive=sum(n[:,0]>0),depth=depth[0],
                loo_min=loo.min(),loo_max=loo.max(),max_share=d[:,0].max()/power,peak=delta(score.argmax()/NPH,0),
                local=j0[np.argmax(score[j0])]/NPH,rand=(1+s)/(reps+1),flip=(1+flips)/(reps+1),rank=1+np.sum(score>score[0]+1e-8),score=score[0])
def run():
    rows=[];details=[]
    for v in focus[:3]:
        group=[]
        for p in sorted(D.glob(v+'-s*.fits')):
            group+=extract(p,v)
        details.extend([m[0]for m in group])
        for nc,a in [(5,0),(2,0),(10,0),(5,1)]:
            for label in ['all','pre','post']:
                q=[m for m in group if m[0]['pcs']==nc and m[0]['ap']==a and (label=='all' or m[0][label])]
                if not q:continue
                r=summarize(q,v,label,nc,a);rows.append(r)
                if nc==5 and not a:print(r,flush=True)
        g=[m for m in group if m[0]['pcs']==5 and m[0]['ap']==0]
        np.savez(D/(v+'-proj.npz'),**{k:np.array(z) for k,z in zip(['num','den','maps','x','y'],list(zip(*g))[1:])})
    pd.DataFrame(rows).to_csv('tess.csv',index=False,float_format='%.9g')
    pd.DataFrame(details).to_csv('sectors.csv',index=False,float_format='%.8g')
if __name__=='__main__':run()
