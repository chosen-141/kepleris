"""Period scans in frequency space. Times in days, flux in ppm."""
import numpy as np
from astropy.timeseries import BoxLeastSquares
from kepleris.preprocessing.curves import mad

def phase(t,p,e):
    return (t-e+p/2)%p-p/2

def search(t,y,nfreq=3000,lo=.65,hi=12,durations=(1,2,3,4.5),oversample=4):
    use=np.isfinite(y)
    t,y=t[use],y[use]
    noise=mad(np.diff(y))/np.sqrt(2)
    # A running median can exactly track a monotone stretch. Do not divide by zero.
    if noise<=0:
        noise=np.std(np.diff(y))/np.sqrt(2)
    if not np.isfinite(noise) or noise<=0:
        raise ValueError('No measurable flux scatter')
    y=np.minimum(y,np.median(y)+6*max(noise,mad(y)))
    grid=1/np.linspace(1/hi,1/lo,nfreq)
    result=BoxLeastSquares(t,y,dy=noise).power(grid,np.array(durations)/24,oversample=oversample,objective='snr')
    i=np.nanargmax(result.power)
    p,d,e=result.period[i],result.duration[i],result.transit_time[i]
    return dict(period=p,epoch=e,duration=24*d,depth=result.depth[i],snr=result.depth_snr[i],
                contrast=(result.power[i]-np.median(result.power))/max(mad(result.power),1e-8)),result

def refine(t,y,peak,nfreq):
    f=1/peak['period']
    df=2*(1/.65-1/12)/nfreq
    return search(t,y,121,1/(f+df),1/(f-df),(.75,1,1.5,2,2.5,3,4,5,6),8)[0]
