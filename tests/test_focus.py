import numpy as np
import pytest

from kepleris.validation.focus import good, pulse_scan, stack_test, windows


def test_flag_and_baseline():
    t = np.arange(-180, 181)/720.
    d = {'TIME': t, 'QUALITY': np.zeros(t.size, dtype=int),
         'PDCSAP_FLUX': 1+t, 'SAP_FLUX': 1+t}
    d['QUALITY'][180] = 512
    on, base = windows(d, 0)
    assert not good(d)[180] and not on[180]
    assert np.isclose(base(d['SAP_FLUX']), 1)
    with pytest.raises(ValueError):
        windows(d, 1)


def test_coincident_pulses():
    rng = np.random.default_rng(29)
    t = np.arange(500)/720
    x = rng.normal(0, .001, t.size)
    y = x.copy()
    y[200:207] += .05
    assert not pulse_scan(t, y, x, 5)
    assert len(pulse_scan(t, y, y, 5)) == 1


def test_spectrum_shift_preserves_flat_null():
    result = stack_test(np.ones((3, 2500)), draws=4)
    assert result['peak'] == 3
    assert result['null_q95'] == 3
    assert result['exceeds'] == 4


def test_injected_dip_on_curved_baseline():
    from kepleris.validation.revisit import baseline_depth
    u=np.linspace(-1.7,1.7,401)
    core=np.abs(u)<.5
    side=(np.abs(u)>.6)&(np.abs(u)<1.6)
    y=(1+.001*u+.003*u**2)*(1-.002*core)
    assert abs(baseline_depth(u,y,core,side,2)-2000)<.01
