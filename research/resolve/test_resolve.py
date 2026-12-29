"""Consistency checks using only the released measurements."""

import numpy as np
import pandas as pd
from pathlib import Path

P = Path(__file__).parent


def read(name):
    return pd.read_csv(P / (name + ".csv"))


def test_archive_accounting():
    f = read("exposures")
    assert len(f) == 290
    assert f.sha256.count() == 275
    assert set(f.dropna().id) == set(read("cfht").id) | set(read("skipped").id)
    assert len(read("cfht")) == 83 and len(read("skipped")) == 192


def test_positions():
    h = read("hst")
    assert (
        len(h) == 3
        and h.to_kepler.max() < 0.06
        and h.relative_sep.between(1.48, 1.52).all()
    )
    a = read("sky").query('bands=="griz" and group=="band"').iloc[0]
    assert np.hypot(a.east - h.east.mean(), a.north - h.north.mean()) < 0.09
    assert read("centroids").nflag2.max() == 0


def test_prediction():
    a = read("curves")
    assert len(a) == 64 and a.in_eclipse.sum() == 17 and a.night.nunique() == 7
    x = a.loss - a.groupby("band").loss.transform("mean")
    y = a.contrast - a.groupby("band").contrast.transform("mean")
    r = np.corrcoef(x, -y)[0, 1]
    assert np.isclose(r, read("permutation").query('subset=="griz"').at_zero.iloc[0])
    assert np.isclose(-(x @ y) / (x @ x), 0.0105607, atol=1e-6)
    assert (read("amplitudes").observed_fraction > 0).all()
    n = read("nights")
    assert np.isclose(n.cross.sum() / n.information.sum(), 0.011805, atol=1e-6)


def test_controls():
    c = read("controls")
    assert len(c) == 44
    assert c.constant.max() < 0.010 and np.allclose(
        c.planted - c.constant, 0.010, atol=0.00075
    )
    a = read("angles")
    assert len(a) == 48 and a.loc[a.loss.idxmax()].angle == 0
    assert read("ztf_fold").n.sum() == 1171
