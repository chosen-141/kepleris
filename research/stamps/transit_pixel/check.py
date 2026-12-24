"""Offline verification of raw and residual window counts and sky scores."""

from pathlib import Path
import numpy as np
import pandas as pd

out = Path(__file__).resolve().parent
joint = pd.read_csv(out / "joint.csv")
for method in ["raw", "residual"]:
    a = pd.read_csv(out / f"{method}_events.csv")
    q = pd.read_csv(out / f"{method}_quarters.csv")
    p = pd.read_csv(out / f"{method}_images.csv")
    assert len(p) == len(q) * 49
    for row in q.itertuples():
        val = a[(a.phase == row.phase) & (a.q == row.q)].loss
        assert len(val) == row.n
        assert np.isclose(val.mean(), row.loss)
        assert np.isclose(val.sem(), row.sem)
        assert (val > 0).sum() == row.positive
    for row in joint[joint.method == method].itertuples():
        assert len(a[a.phase == row.phase]) == row.events
        assert row.peak >= row.matched
        assert np.isclose(row.radius, np.hypot(row.east, row.north))
g = pd.read_csv(out / "neighbors.csv", dtype={"source_id": str})
assert g.iloc[0].source_id == "2051293427302195584"
np.testing.assert_allclose(g.primary + g.primary_gap, g.primary.iloc[0])
np.testing.assert_allclose(g.secondary + g.secondary_gap, g.secondary.iloc[0])
print("Window, image and sky checks passed")
