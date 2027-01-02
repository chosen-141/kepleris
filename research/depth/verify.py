"""Release checks on derived data. Does not access the network."""

import pandas as pd, numpy as np


def read(k):
    return pd.read_csv(k + ".csv")


d = read("targets")
assert len(d) == d.name.nunique() == 47 and sum(d.known) == 12
assert set(d.name) == set(read("refits").query("selected").name)
v = read("validation")
assert not v.duplicated(["name", "band"]).any() and len(v) == 94
assert len(v.query('band=="4V" and not known and strict')) == 12
assert read("control").control.nunique() == 470
assert read("visibility_trials").missed.tolist() == [0, 0, 19]
assert read("simulation").trials.sum() == 96256
a = pd.concat([read(k) for k in ["space", "middle", "extra"]])
b = pd.concat([read(k) for k in ["mast", "middle_log", "extra_log"]])
assert len(b) == 356 and not b.duplicated(["name", "sector"]).any()
assert not a.duplicated(["name", "sector"]).any()
assert len(a) == len(b.query('status=="ok"')) == 346
assert a[a.error >= 0.10].n.sum() == 2504184
assert (a.error >= 0.10).sum() == 320
c = read("pixel_check").merge(a)
assert len(c) == 59 and ((c.error < 0.1) == (c.center < 1)).all()
q = read("replay")
assert len(q) == 59 and np.allclose(q.response, q.response_replayed, atol=1e-6)
e = read("evidence")
assert e.stable.sum() == 10 and e.support.eq(True).sum() == 8
g = read("trend")
g = g[g["sample"] == "extra"]
assert (g.slope * g.expected > 0).sum() == 7
assert g.n.sum() == sum(a[a.error >= 0.10].groupby("name").size().loc[g.name]) - sum(
    read("space").query("error>=.1").groupby("name").size().loc[g.name]
)
assert read("crowding").name.nunique() == 47
assert set(e.name) == set(d.name)
assert read("prior")["query"].nunique() == 59
assert len(read("history")) == 33
assert read("tails").query("name in @e.name").name.nunique() == 47
deltas = read("cadence")
strong = deltas[
    (abs(deltas.slope) > 2 * deltas.err) & (abs(deltas.aperture) > 2 * deltas.apErr)
]
assert set(strong.name.str[-5:]) == {"29543", "06409", "03096"}
print("Release checks passed")
