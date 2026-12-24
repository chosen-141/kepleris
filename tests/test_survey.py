import numpy as np
from kepleris.preprocessing.curves import flatten,binflux
from kepleris.transits.boxes import phase,search,refine
from kepleris.crossmatching.ephemerides import outside
from kepleris.validation.events import diagnostics
from kepleris.transits.survey import extremes

def test_no_bridge():
    t=np.r_[np.arange(0,2,.01),np.arange(2.5,4.5,.01)]
    z=flatten(t,np.where(t<2,1.,3.))
    assert np.allclose(z,0)

def test_time_bins():
    t=np.arange(100)/720
    x,y=binflux(t,np.ones(100))
    assert len(x)==20 and np.allclose(y,1)

def test_mask():
    t=np.array([0.,.01,1.,2.01])
    assert outside(t,[dict(period=2.,epoch=0.,duration=1.)]).tolist()==[False,False,True,False]

def test_recovery():
    t=np.arange(0,24,1/144)
    dip=np.abs(phase(t,2.423,.23))<.06
    y=np.random.default_rng(72).normal(0,130,len(t))-dip*1150
    a=np.vstack([t,1+y/1e6,1+y/1e6,y,y,y])
    first,_=search(t,y)
    fit=refine(t,y,first,3000)
    assert abs(fit['period']-2.423)<.005
    assert 900<fit['depth']<1400
    assert diagnostics(a,y,fit,np.ones(len(y),bool))['positive']==1

def test_isolated():
    t=np.arange(0,10,1/720)
    y=np.random.default_rng(10).normal(0,100,len(t))
    y[abs(t-3)<.02]+=5000
    assert abs(extremes(t,y)['bright_time']-3)<.03
