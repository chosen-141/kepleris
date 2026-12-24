"""Kepler deficit centroids, no PSF or sub-pixel precision assumption."""
from pathlib import Path
import sys,numpy as np,pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
root=Path(sys.argv[1])
out=Path(__file__).parent
# Period, epoch in BKJD, target RA Dec, optional binary RA Dec from Kirk table.
config={
7515679:(5.546083089,133.50348,287.80722,43.188782),
8916492:(4.02378908,136.23411,301.26144,45.104893),
7879404:(.392697,55075.819465-54833,287.12534,43.601151,287.12464,43.60018),
7432476:(.4084587,55000.077595-54833,287.71457,43.02739,287.71483,43.02622),
8906045:(2.3474789,54954.933889-54833,298.28323,45.130939,298.28225,45.13012)}
rng=np.random.default_rng(425)
rows=[]
for path in sorted(root.glob('*targ.fits.gz')):
    with fits.open(path,memmap=False) as h:
        k=h[0].header['KEPLERID']
        if k not in config: continue
        q=h[0].header['QUARTER']
        p,t0,*pos=config[k]
        w=WCS(h[2].header)
        a=w.all_world2pix(np.reshape(pos,(-1,2)),0)
        m=h[2].data>0
        d=h[1].data
        good=(d['QUALITY']==0)&np.isfinite(d['TIME'])&np.isfinite(d['FLUX'][:,m]).all(axis=1)
        t,flux=d['TIME'][good],d['FLUX'][good][:,m].astype(float)
        phase=(t-t0)/p
        n=np.rint(phase)
        x=phase-n
        z=[]
        for i in np.unique(n):
            if len(pos)>2:
                inner=(n==i)&(abs(x)<.08)
                outer=(n==i)&(abs(abs(x)-.25)<.08)
                if not inner.any() or not outer.any():continue
                z.append(flux[outer].mean(0)-flux[inner].mean(0))
            else:
                delta=(phase-i)*p
                dt=.045 if k==7515679 else .06
                inner=abs(delta)<dt
                outer=(abs(delta)>1.6*dt)&(abs(delta)<3.6*dt)
                if inner.sum()<3 or min((outer&(delta<0)).sum(),(outer&(delta>0)).sum())<3:continue
                trend=np.polynomial.polynomial.polyfit(delta[outer]/dt,flux[outer],2)
                z.append(np.mean(np.polynomial.polynomial.polyval(delta[inner]/dt,trend).T-flux[inner],0))
        if not z:continue
        z=np.array(z)
        yx=np.argwhere(m)[:,::-1]
        base=np.median(flux,axis=0)
        # Use same pixels for all bootstraps. Avoid selecting on eclipse depth.
        use=base>0.01*np.max(base)
        def loc(f):
            return (f[:,use]@yx[use])/f[:,use].sum(axis=1,keepdims=True)
        xy=loc(z.mean(0,keepdims=True))[0]
        ref=loc(base[None,:])[0]
        b=loc(rng.multinomial(len(z),np.ones(len(z))/len(z),size=1000)@z)
        diff=(xy-ref)
        sky=(w.all_pix2world([xy,ref],0)[0]-w.all_pix2world([xy,ref],0)[1])*[np.cos(np.deg2rad(pos[1]))*3600,3600]
        rows.append([k,q,len(z),use.sum(),z[:,use].sum(1).mean(),np.linalg.norm(xy-a[0]),np.linalg.norm(xy-a[-1]) if len(a)>1 else np.nan,np.linalg.norm(ref-a[0]),np.linalg.norm(diff),*sky,np.percentile(np.linalg.norm(b-xy,axis=1),95)])
df=pd.DataFrame(rows,columns='kic quarter events pixels deficit_e_s target_px binary_px baseline_target_px shift_px east_arcsec north_arcsec bootstrap95_px'.split())
df.to_csv(out/'pixels.csv',index=False,float_format='%.7g')
print(df.round(3).to_string(index=False))
