"""Offline consistency checks for the eclipses and seasonal effect."""

from pathlib import Path
import numpy as np
import pandas as pd

base = Path(__file__).parent


def read(name):
    return pd.read_csv(base / (name + ".csv"))


def test_box_windows():
    B = read("residuals")
    assert len(B) == 480
    assert B.groupby("polarity").repeat.sum().to_dict() == {"dip": 29, "peak": 19}
    row = B[(B.kic == 2437884) & (B.polarity == "dip")].iloc[0]
    assert round(row.test_n * row.test_positive) == 269 and row.test_n == 286
    x = read("transit_aliases")
    assert x.loc[~(x.pub_match | x.f1_match), "kic"].tolist() == [2437884]


def test_clocks():
    E = read("transit_events")
    D = read("transit_tests")
    for r in D[(D.subset == "all") & (D.baseline == "line")].itertuples():
        y = E[E.phase == r.phase].depth
        assert len(y) == r.n and np.isclose(y.mean(), r.depth_scaled)
    assert read("transit_scan").nlargest(1, "ratio").phase.iloc[0] == 0.5025
    a = read("transit_lit/releases")
    assert a.gaia_sep.count() >= 4 and a.gaia_sep.max() < 0.124


def test_orientation():
    G = read("seasonal")
    s = G[(G.phase == 0) & (G.q < 17)].sort_values("q")["mean"].values.reshape(4, 4)
    assert np.all(s.argsort(axis=1) == [1, 2, 3, 0])
    assert G["size"].sum() == len(read("transit_events"))
    a = read("season_tests").iloc[0]
    assert (
        a.as_large == 1
        and a.total == 24**3
        and 0.84 < a.year_held_out_mse_reduction < 0.85
    )


def test_scales():
    R = read("../energy/scales")
    f = R.query('pre==60 and minutes==60 and temp==9000 and profile=="HEASARC_photon"')
    assert len(R) == 432 and len(f) == 4
    x = f.query("tic==197960398").iloc[0]
    assert np.isclose(x.vega_erg, 1.167e36, rtol=0.001)
    assert np.isclose(x.ed_s, 9211.02, atol=0.1)
