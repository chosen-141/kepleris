"""Common OGLE ephemerides. Coefficients of unit-depth flux waveform from I only."""
import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent.parent/"magellanic"))
from obtain import *
from clockfit import *
from scipy.optimize import least_squares
import warnings
@lru_cache(None)
def clocks():
    return pd.read_csv(Path(__file__).resolve().parent.parent/'magellanic'/'clock.csv').set_index('name')
@lru_cache(None)
def ephem(v):
    R=clocks().loc[code(v)]
    T=prepared(code(v))
    m=offset(T,R,np.array([R.d1,R.d2]))
    z=np.arange(2048)/2048
    flux=10**(-.4*(basis(z,1,np.arange(1,9))@m[1]))
    n=12
    b=np.linalg.lstsq(basis(z,1,np.arange(1,n+1)),(flux-flux.mean())/np.ptp(flux),rcond=None)[0]
    return R,m[0],b
def rotvec(b,delta):
    k=len(b)//2
    z=np.exp(2j*np.pi*np.atleast_1d(delta)[:,None]*np.arange(1,k+1))
    v=z*(b[:k]-1j*b[k:])
    return np.column_stack((v.real,-v.imag))
def synth(t,v):
    r,d,b=ephem(v)
    return basis(ph(t,r,d),1,np.arange(1,len(b)//2+1))@b
