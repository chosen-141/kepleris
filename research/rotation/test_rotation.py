"""Offline consistency checks for the archived pulse experiment."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent


def test_counts_and_phase_concentration():
    events = pd.read_csv(BASE/'phases.csv')
    obs = pd.read_csv(BASE/'activity.csv')
    src = pd.read_csv(BASE.parent/'focus/pulses.csv')
    summary = json.loads((BASE/'results.json').read_text())
    assert len(events) == len(src) == obs['all'].sum()
    np.testing.assert_allclose(events.btjd, src.btjd, rtol=0, atol=1e-6)
    for row in summary['test']:
        phase = events['phase_'+row['reduction'].lower()]
        assert phase.between(0,1,inclusive='left').all()
        for j in [1,2]:
            measured = abs(np.exp(2j*np.pi*j*phase).mean())
            assert abs(row[f'R{j}']-measured)<1e-8


def test_real_and_injected_events_separated():
    data = pd.read_csv(BASE/'recovery.csv')
    assert data.injections.sum()==2100
    assert data.recovered.between(0,data.injections).all()
    assert not {'btjd','phase_pdc','phase_sap'} & set(data)
    images = pd.read_csv(BASE/'pixels.csv')
    controls = pd.read_csv(BASE/'controls.csv')
    for time in images.btjd:
        group = controls[np.isclose(controls.peak,time,rtol=0,atol=1e-6)]
        assert group.tic.nunique()==13 and (group.tic==231090784).sum()==1
