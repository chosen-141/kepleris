"""Verify measurement dependencies and reproducibility without network access."""

from pathlib import Path
import hashlib
import pandas as pd
import numpy as np
import sys

ROOT = Path(__file__).resolve().parent


def data(n):
    return pd.read_csv(ROOT / (n + ".csv"))


R = data("receipts")
C = data("curves")
assert len(R) == 63 and len(C) == 59 and C.tic.nunique() == 32 and C.n.sum() == 5142185
assert not set(R.sha256) & set(
    pd.read_csv(ROOT.parent / "coolstars/extension/receipts.csv").sha256
)
if len(sys.argv) > 1:
    cache = Path(sys.argv[1])
    for f in R.itertuples():
        assert hashlib.sha256((cache / f.filename).read_bytes()).hexdigest() == f.sha256
    print("All 63 input digests verified")
ep = data("rotation")
assert ep.fit_cpd.between(3.855, 3.858).all()
assert np.allclose(ep.period_min, 1440 / ep.fit_cpd)
assert ep.n.min() > 2800
R = data("origin")
assert (R.target_model_max < R.neighbor_model_min).all()
D = data("trains")
assert len(D) == 210 and D.tic.nunique() == 105 and D.valid.sum() == 82457
assert D.iloc[0].tic == 206556679 and D.iloc[0].score > D.iloc[1].score * 15
J = data("cycles")
Z = data("decay")
for key, y in J.groupby(["cadence_s", "reduction", "method"]):
    y = y.set_index("cycle")
    h = y.real + 1j * y.imag
    other = h.drop([0, 1, 2])
    a, b, c = np.abs(h.loc[[0, 1, 2]] - other.mean())
    ratio = c * a / b**2
    assert len(other) == 80 and 3 < ratio < 3.6
    row = Z.set_index(["cadence_s", "reduction", "method"]).loc[key]
    assert np.isclose(c, row.observed_c) and np.isclose(b * b / a, row.predicted_c)
    assert 159 < row.tau_ab < 165 < 320 < row.tau_bc < 350
assert len(data("detector")) == 80
assert len(data("short")) == 11 and data("short").prior.sum() == 9
assert len(data("injections").query("multiplier>0")) == 512
assert len(data("slow_scan")) == 380 and len(data("fast_scan")) == 283
assert np.allclose(
    data("stationary").conditional_tail, (data("stationary").pass_null + 1) / 20001
)
print(
    "Cadence, phase, amplitude, controls, position, injections and search checks passed"
)
