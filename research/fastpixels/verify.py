"""Independent algebra, quadrature and output checks. Uses committed CSVs."""

import numpy as np
import pandas as pd
from cap import project
from columns import R, P, projected, support
from mixture import step_bounds, conditional


def check():
    rng = np.random.default_rng(206556679)
    p = rng.uniform(0.001, 10.0, (300, 6))
    cells = np.array([[x, y] for x in [853, 854] for y in [495, 496, 497]])
    f = p.sum(1)
    xy = p @ cells / f[:, None]
    assert np.allclose(projected(f, xy, cells), p.reshape(300, 2, 3).sum(2))
    assert 0 <= support(cells, xy[0]) <= 1 - p[0].max() / f[0] + 1.0e-8
    for r in [0.1, 0.3, 0.6]:
        got = project(np.array([-1.0, 0.0, 1.0]), r, 0, 64)
        assert np.allclose(
            got, [0, (r - np.sin(r) * np.cos(r)) / np.pi, np.sin(r) ** 2], atol=5.0e-7
        )
    for _ in range(500):
        x = rng.uniform(0.01, 0.99, 10)
        w = rng.dirichlet(np.ones(10))
        a, b, c, d, e = x[None, :] ** np.arange(5)[:, None] @ w
        fast, slow, lo, hi, lo4, hi4 = step_bounds(a, b, c)
        assert -P / np.log(x.min()) <= fast <= slow <= -P / np.log(x.max())
        dl, dh = conditional(a, b, c, e)[:2]
        assert lo <= dl <= d <= dh <= hi and lo4 <= e <= hi4
    h = pd.read_csv(R / "calibration.csv").query("mask==2")
    assert len(h) == 13 and h.n.sum() == 201067 and h.position_max.max() < 4.1e-8
    cols = pd.read_csv(R / "columns.csv")
    assert cols.as_large.eq(0).all() and cols.third_factor.min() > 3.0
    q = pd.read_csv(R / "constraints.csv")
    assert (
        q.off_brightest.min() > 0.287
        and q.query("sector==104").off_brightest.min() > 0.428
    )
    g = pd.read_csv(R / "sources.csv", dtype={"Gaia": str})
    others = g[g.Gaia != "4910314961376339584"]
    assert (
        others.margin.min() > 0.12
        and others.query("cadence_s==20").ambiguous.max() == 0
    )
    b = pd.read_csv(R / "bounds.csv")
    assert b.D.isna().all() and b.C_factor.min() > 2
    assert np.allclose(b.D_lower, b.C**2 / b.B)
    m = pd.read_csv(R / "models.csv")
    assert len(m) == 56 and m.cv30.notna().all()
    c = pd.read_csv(R / "caps.csv")
    assert len(c) == 30 and c.integration_error.max() < 0.0001
    assert c.query("omit<0").xcorr_C.between(20, 21).all()
    print("Passed detector, geometry, moment bounds and output checks.")


if __name__ == "__main__":
    check()
