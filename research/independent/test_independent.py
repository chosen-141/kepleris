"""Offline checks of the time origin, sign convention and published counts."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import numpy as np
import pandas as pd

spec = spec_from_file_location('tess_check', Path(__file__).with_name('check.py'))
check = module_from_spec(spec)
spec.loader.exec_module(check)


def test_time_and_phase_sign():
    assert abs(check.EPOCH + 2033.49652)<1e-7
    t = 1690 + np.arange(25*720)/720
    angle = 2*np.pi*(t-check.EPOCH)/check.PERIOD
    u = (t-check.EPOCH+check.PERIOD/2)%check.PERIOD-check.PERIOD/2
    y = 65*np.sin(angle)-2100*check.template(u)+500*np.sin(2*np.pi*.781*t)
    fits,_ = check.phasefit(t,y)
    assert abs(fits[8][0][1]-65)<3
    events = [d for _,_,_,_,d in check.local(t,fits[8][1])]
    assert abs(np.mean(events)-2100)<30


def test_manifest_and_events():
    events = pd.read_csv(check.ROOT/'events.csv')
    stats = pd.read_csv(check.ROOT/'fits.csv').query('degree==2 and flux=="PDCSAP" and modes==8')
    assert len(stats)==len(pd.read_csv(check.ROOT/'inputs.csv'))
    for flag,key in [(0,'depth'),(1,'secondary')]:
        values = events.query('secondary==@flag').groupby('sector').depth_ppm.mean()
        np.testing.assert_allclose(stats[key],values,atol=.001)
