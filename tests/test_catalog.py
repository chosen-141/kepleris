"""Small deterministic checks. Synthetic tests never enter the observing ledger."""
import numpy as np
import pandas as pd
import pytest

from kepleris.anomalies.catalog import CDPP, peer_residuals, percentile
from kepleris.anomalies.catalog_gaia import match
from kepleris.anomalies.catalog_light import analyze, product


def test_peer_excludes_target_even_with_identical_coordinates():
    table = pd.DataFrame(np.repeat([[100], [100], [1000]], len(CDPP), axis=1), columns=CDPP)
    table = table.assign(kepmag=11, teff=6000, logg=4.2, dataspan=1000, dutycycle=.85)
    residual, radius = peer_residuals(table, k=2)
    np.testing.assert_allclose(residual[2], 1)
    np.testing.assert_allclose(residual[0], -.5)
    np.testing.assert_allclose(radius, 0)
    with pytest.raises(ValueError):
        peer_residuals(table, k=3)


def test_equal_scores_get_equal_ranks():
    np.testing.assert_allclose(percentile(np.array([2, 1, 1])), [100, 50, 50])


def test_product_path_and_period():
    assert product(7879404, 2) == "lightcurves/0078/007879404/kplr007879404-2009259160929_llc.fits"
    t = np.arange(0, 75, .020434)
    f = 1 + .01 * np.sin(2 * np.pi * t / .813)
    other = np.cos(t)
    stats = analyze([t, f, 3*f, other, other, other], .95)
    assert abs(stats["period"] - .813) < .0005
    assert min(stats["power"], stats["sap"]) > .99
    assert stats["bkg"] < .01
    with pytest.raises(ValueError):
        analyze([t[:5]] * 6, .9)


def test_separate_variable_neighbor_from_target():
    targets = pd.DataFrame(dict(kepid=[1], ra=[290.], dec=[0.]))
    sources = pd.DataFrame(dict(
        source_id=["2105626305482465280", "2105626305485622784"],
        ra=[290.001, 290.0001], dec=[0., 0.], phot_g_mean_mag=[12.5, 11.8],
        phot_variable_flag=["VARIABLE", "NOT_AVAILABLE"], best_class_name=["ECL", None],
        ruwe=[1., 1.]))
    row = match(targets, sources)[0]
    assert row["gaia"] == "2105626305485622784"
    assert row["neighbor"] == "2105626305482465280"
    assert row["nvar"] == "ECL" and row["nsep"] == pytest.approx(3.6)
