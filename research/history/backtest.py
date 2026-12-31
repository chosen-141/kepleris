"""Backward comparisons against untouched MACHO and OGLE-II series."""
from positions import H,catalog
from disks import visible
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from astropy import units as u
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
names={'L07352':'23.4150.200','L14013':'3.6849.373','S02454':'212.16132.4864'}
def cat(n):return catalog().loc['OGLE-'+n[0]+'MC-ECL-'+n[1:]]
def data(n):
    if n=='S02454':
        for band in ['Idia','I','B','V']:
            raw=np.loadtxt(H/(band+'.dat'+(''if band=='Idia'else'.gz')),usecols=(0,1,2))
            t,y,e=raw.T
            yield 'OGLE2_'+band,t-2450000,y,e
    path=H/(names[n]+'.txt')
    if not path.exists():return
    d=pd.read_csv(path,sep=';',header=None)
    t=d[4].to_numpy()-49999.5
    r=cat(n)
    clock=Time(t+2450000,format='jd',scale='utc',location=EarthLocation.from_geocentric(0,0,0,u.m))
    t+=clock.light_travel_time(SkyCoord(r.ra*u.deg,r.dec*u.deg),kind='heliocentric').to_value(u.day)
    for band,j in [('R',9),('B',24)]:
        keep=d[j+14]==1
        yield 'MACHO_'+band,t[keep],d[j][keep].to_numpy(),d[j+1][keep].to_numpy()
def clean(t,y,e):
    k=(e>0)&(e<.15)&np.isfinite(y)&np.isfinite(t)
    if not k.sum():return [q[k]for q in (t,y,e)]
    k&=abs(y-np.median(y[k]))<.6
    t,y,e=t[k],y[k],e[k]
    return t,1-10**(-.4*(y-np.median(y))),1/(.025**2+e**2)
def zval(r):return np.array([r.b,r.a,r.e,r.w,r.U,r.i,r.sumR,r.A,r.B,r.curve])
def pred(n,t,r,shift=0):
    c=cat(n)
    return visible(t,((t-c.E)/c.P+shift)%1,zval(r),r.ratio,r.limb)
def compare(y,x,w):
    avg=lambda v: np.average(v,weights=w)
    y=y-avg(y);x=x-avg(x)
    b=max(0.,avg(x*y)/max(1.e-12,avg(x*x)))
    return np.sqrt(avg((y-b*x)**2)),avg(x*y)/max(1e-12,np.sqrt(avg(x*x)*avg(y*y))),b,(y-b*x)**2
def run():
    models=pd.read_csv('../next/disks.csv')
    rows=[];scores=[];counts=[]
    for n in names:
        for band,t,y,e in data(n):
            raw=len(t)
            t,y,w=clean(t,y,e)
            counts.append([n,band,raw,len(t)])
            print(n,band,raw,len(t),flush=True)
            if len(t)<10:continue
            for r in models[(models.name==n)&(models.variant=='default')].itertuples():
                rms,corr,b,err=compare(y,pred(n,t,r),w)
                def cost(q):return compare(y,pred(n,t,r,q),w)[0]
                scans=np.linspace(-.1,.1,81)
                center=scans[np.argmin([cost(q) for q in scans])]
                z=minimize_scalar(cost,bounds=(center-.0025,center+.0025),method='bounded')
                rows.append([n,band,raw,len(t),t.min(),t.max(),r.stage,r.fixed,r.U,rms,corr,b,z.x,z.fun])
                if r.stage=='all':
                    for k in np.unique(t//365.25):
                        j=t//365.25==k
                        scores.append([n,band,r.fixed,int(k),j.sum(),np.sqrt(np.average(err[j],weights=w[j]))])
    pd.DataFrame(counts,columns='target band available used'.split()).to_csv('counts.csv',index=False)
    a=pd.DataFrame(rows,columns='target band available used start stop training fixed U rms correlation scale phase_correction corrected_rms'.split())
    a.to_csv('predictions.csv',index=False,float_format='%.8g')
    pd.DataFrame(scores,columns='target band fixed epoch n rms'.split()).to_csv('blocks.csv',index=False,float_format='%.8g')
    print(a[a.training=='all'][['target','band','used','U','rms','correlation','phase_correction','corrected_rms']].round(5).to_string(index=False))
if __name__=='__main__':run()
