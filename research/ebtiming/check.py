"""Offline audit. Run from research/ebtiming with the saved CSVs."""

import numpy as np
import pandas as pd
from gaia_orbit import regress, shape, geometry, target
from validate import held
from physics import AU_SECONDS
from astropy.time import Time


def check():
    f = pd.read_csv("screen.csv").set_index("KIC")
    assert f.index.nunique() == 1274 and f.n.sum() == 7804813
    assert f.weeks.count() == 974 and len(f[(~f.prior) & f.weeks.notna()]) == 740
    assert f.r_common.abs().idxmax() == target
    q = pd.read_csv("weekly.csv")
    o = pd.read_csv("orbit.csv").iloc[0]
    assert str(o.source_id) == "2129561440969123200"
    t = q.bjd_minus_2400000.to_numpy()
    assert len(q) == 204 and (t < 56010).sum() == 150
    y = (q.primary + q.secondary).to_numpy() / 2
    np.testing.assert_allclose(y, q.average)
    g = shape(t, o)
    np.testing.assert_allclose(g, q.gaia, atol=1e-7)
    a, r, err, y0, h = regress(t, y[:, None], g)
    np.testing.assert_allclose(
        [a[0], r[0]], [-99.6311591071, -0.90765960495], rtol=1.0e-7
    )
    np.testing.assert_allclose(h * a[0], q.light_time, atol=2e-6)
    np.testing.assert_allclose(err[:, 0], q.residual, atol=2e-6)
    x, i, cs = geometry(o)
    # Verify that the 3D reconstructed basis vectors are orthogonal and equally long.
    frame = np.vstack(
        [
            [o.a_thiele_innes, o.f_thiele_innes],
            [o.b_thiele_innes, o.g_thiele_innes],
            x * np.sin(i) * cs,
        ]
    )
    np.testing.assert_allclose(frame.T @ frame, x * x * np.eye(2), atol=1e-8)
    std = held(t, y, g, AU_SECONDS * x * np.sin(i) / o.parallax)
    np.testing.assert_allclose(std, [69.130574, 34.494758, 34.644385], atol=2.0e-5)
    p = (
        pd.read_csv("physical_scales.csv")
        .query('model=="gaia_sign70"')
        .set_index("quantity")
        .nominal
    )
    for m in [0.8, 1.2, 1.6, 2.0, 2.4]:
        third = p[f"m3_solar_at_{m:g}"]
        val = (third * np.sin(i)) ** 3 / (m + third) ** 2
        np.testing.assert_allclose(val, p["mass_function_solar"], rtol=0.00001)
    times = pd.read_csv("forecast.csv")
    z = Time(times.date_tdb.to_numpy(dtype=str), format="iso", scale="tdb").jd - 2400000
    der = (shape(z + 0.001, o) - shape(z - 0.001, o)) / 0.002
    np.testing.assert_allclose(
        times.rv_kms, der * 299792.458 / 86400 * a[0], rtol=1.0e-6
    )
    I = pd.read_csv("injection.csv").set_index("inserted_s")
    assert (
        I.placements.sum() - I.loc[0, "placements"] == 5912
        and I.loc[100, "passed"] == 396
    )
    assert len(pd.read_csv("rebin.csv")) == 30
    print(
        "Timing, holdout, 3D geometry, mass function, velocity and count checks passed."
    )


if __name__ == "__main__":
    check()
