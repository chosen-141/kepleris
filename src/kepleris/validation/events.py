"""Tests at a fixed ephemeris. Statistics are diagnostic, not false alarm probabilities."""
import numpy as np
from kepleris.transits.boxes import phase
from kepleris.preprocessing.curves import mad,flatten

def diagnostics(a,y,peak,mask):
    t,f,s,b,c1,c2=a
    p,e,d=peak['period'],peak['epoch'],peak['duration']/24
    ph=phase(t,p,e)
    valid=np.isfinite(y)&mask
    inside=(np.abs(ph)<d/2)&valid
    side=(np.abs(ph)>d*.7)&(np.abs(ph)<min(d*2,p*.3))&valid
    sec=(np.abs(ph)>p/2-d/2)&valid
    cycle=np.rint((t-e)/p).astype(int)
    noise=max(mad(np.diff(y))/np.sqrt(2),1e-6)
    def delta(z,I=inside,O=side):
        return np.nanmedian(z[O])-np.nanmedian(z[I]) if O.any() and I.any() else np.nan
    depths=[]
    for k in np.unique(cycle[inside]):
        I=inside&(cycle==k)
        O=side&(cycle==k)
        if I.sum()>=max(2,.45*d/np.median(np.diff(t))) and O.sum()>=3:
            depths.append((k,delta(y,I,O)))
    even,odd=[[z for k,z in depths if k%2==j] for j in (0,1)]
    vals=np.array([z for k,z in depths])
    mid=np.median(vals) if len(vals) else np.nan
    err=max(mad(vals),noise/np.sqrt(max(1,d/np.median(np.diff(t))))) if len(vals) else np.nan
    oe=abs(np.median(even)-np.median(odd))/err/np.sqrt(1/len(even)+1/len(odd)) if odd and even else np.nan
    z=flatten(t,f,1.5)
    sap=flatten(t,s,.8)
    def scale(x):
        return delta(x)/max(mad(x),1e-10)
    return dict(events=len(depths),positive=np.mean(vals>0) if len(vals) else 0,
                event_depth=mid,odd_even=oe,secondary=delta(y,sec),local=delta(y),alt=delta(z),
                sap=delta(sap),centroid=np.hypot(scale(c1),scale(c2)),background=scale(b),
                event_scatter=err,duty=d/p,core=delta(y,inside&(abs(ph)<d*.22)),
                wing=delta(y,inside&(abs(ph)>d*.3)))

def issues(row,c):
    tests={'low S/N':row['snr']>=c['min_snr'],'weak peak':row['contrast']>=c['min_contrast'],
           'few events':row['events']>=c['min_events'],'depth':0<row['depth']<=c['max_depth_ppm'],
           'wide duty':row['duty']<=c['max_duty'],'odd/even':row['odd_even']<=c['max_odd_even_sigma'],
           'inconsistent events':row['positive']>=c['min_supported_fraction'],
           'secondary':row['secondary']<.45*row['depth'],
           'SAP or detrending':min(row['local'],row['alt'],row['sap'],row['event_depth'])>.35*row['depth'],
           'centroid':row['centroid']<.5,'background':abs(row['background'])<.5}
    return ', '.join(k for k,v in tests.items() if not v)
