"""Offline numerical and consistency checks using only committed tables."""
import numpy as np
import pandas as pd
from geometry import occult, light, baseline
from modes import ROOT,basis,projection,ORBIT,P
from physics import orbit


def verify():
    # Uniform disk, full shadow or fully clear. Compare overlap on the limb
    # with the analytic lens area of two circles.
    k=.1
    z=np.array([.4,1.,1.2])
    lens=(k*k*np.arccos(k/2)+np.arccos(1-k*k/2)-.5*k*np.sqrt(4-k*k))/np.pi
    np.testing.assert_allclose(occult(z,k,0,0),[.01,lens,0],atol=2e-7)
    t=np.linspace(-.15,.15,1001)
    profile=light(t,[8.,.9,.05,0],(.3,.2))
    np.testing.assert_allclose(profile,profile[::-1],atol=1e-8)
    assert profile[0]==profile[-1]==0 and profile.min() < -1800
    # Use a well-conditioned basis to test removal near the event centre.
    time=np.tile(np.linspace(-.19,.19,14),3)
    trend=baseline(np.repeat([1,2,3],14),time,2)
    assert abs(trend(time*time+time+5)).max()<1e-12
    # Recover a known doublet with the periodic transit mask applied.
    time=np.arange(0,1470,.1)
    time=time[abs((time+P/2)%P-P/2)>.12]
    X=basis(time,np.array([ORBIT,2*ORBIT,.358823]))
    coeff=np.array([5,11,-82,96,66,-14,56])
    np.testing.assert_allclose(projection(X,X@coeff),coeff,atol=1e-7)
    lines=pd.read_csv(ROOT/"lines.csv")
    assert len(lines)==48
    assert abs(lines.freq[35]-lines.freq[16]-lines.freq[3])<1e-6
    assert abs(lines.freq[44]+lines.freq[3]-4*ORBIT)<1e-8
    siblings=pd.read_csv(ROOT/"siblings.csv")
    assert np.min(abs(siblings.sibling.to_numpy()[:,None]-lines.freq.to_numpy()))>.00068
    pix=pd.read_csv(ROOT/"pixels.csv")
    assert len(pix)==36 and pix.channel.nunique()==4
    geo=pd.read_csv(ROOT/"geometry.csv",index_col=0)
    assert 8.1 < geo.a_over_R.reference < 8.5 and geo.loc["TESS","windows"]==39
    dyn=pd.read_csv(ROOT/"dynamics.csv")
    d=dyn[(dyn.B==3.14)&(dyn.dilution==0)&(dyn.star=="NIR")].iloc[0]
    a,V=orbit(d.host_mass,d.M2_Mj)
    assert abs(a-d.a_Rsun)<1e-5 and V>1000*d.K_kms
    np.testing.assert_allclose(d.tide_at_transit*d.alpha_req/d.alpha,d.tidal_ppm,rtol=1e-6)
    assert len(pd.read_csv(ROOT/"calibration.csv"))==9
    print("Checked disk integral, symmetry, baselines, doublet recovery, maps and physical scales.")


if __name__=="__main__":
    verify()
