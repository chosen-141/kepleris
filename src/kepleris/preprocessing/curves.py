"""Quality filtering and robust, gap-aware detrending."""
import numpy as np
import bottleneck as bn
from astropy.io import fits

def read(path):
    with fits.open(path,memmap=False) as f:
        h=f[0].header
        tess='TICID' in h
        d=f[1].data
        a=np.array([d[k] for k in ('TIME','PDCSAP_FLUX','SAP_FLUX','SAP_BKG','MOM_CENTR1','MOM_CENTR2')],float)
        ok=(d['QUALITY' if tess else 'SAP_QUALITY']==0)&np.isfinite(a[:3]).all(axis=0)
        a=a[:,ok]
        if a.shape[1]<500 or np.median(a[1])<=0 or np.median(a[2])<=0:
            raise ValueError("inadequate usable data")
        meta=dict(id=('TIC '+str(h['TICID']) if tess else 'KIC '+str(h['KEPLERID'])),
                  segment=h['SECTOR' if tess else 'QUARTER'],ra=h['RA_OBJ'],dec=h['DEC_OBJ'],
                  radius=h.get('RADIUS'),mag=h.get('TESSMAG' if tess else 'KEPMAG'),
                  crowd=f[1].header.get('CROWDSAP'),n=a.shape[1],removed=len(d)-a.shape[1])
        return meta,a

def mad(y):
    return 1.4826*np.nanmedian(np.abs(y-np.nanmedian(y)))

def flatten(t,y,days=0.8):
    """Symmetric running median, no interpolation over gaps >0.15 day."""
    k=max(2,int(round(days/np.median(np.diff(t))/2)))
    out=np.full(len(t),np.nan)
    for s in np.split(np.arange(len(t)),np.flatnonzero(np.diff(t)>.15)+1):
        if len(s)<max(5,k//2):
            continue
        z=bn.move_median(np.pad(y[s],k,constant_values=np.nan),2*k+1,min_count=max(4,k//3))[2*k:]
        out[s]=1e6*(y[s]/np.where(z>0,z,np.nan)-1)
    return out

def binflux(t,y,minutes=10):
    ok=np.isfinite(y)
    j=np.floor((t[ok]-t[0])*1440/minutes).astype(int)
    count=np.bincount(j)
    keep=count>=max(1,minutes/1440/np.median(np.diff(t))*.5)
    return tuple(np.bincount(j,weights=a[ok])[keep]/count[keep] for a in (t,y))
