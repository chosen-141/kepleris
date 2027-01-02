"""Tests for the released tables, run without network or raw OGLE photometry."""

from pathlib import Path
import pandas as pd
import numpy as np


def read(name):
    return pd.read_csv(name + ".csv")


a = read("additional")
before = pd.concat([read("../depth/" + f) for f in ("mast", "middle_log", "extra_log")])
assert a.merge(before, on=["name", "sector"]).empty
assert len(a) == 236 and not a.duplicated(["name", "sector"]).any()
assert len(a.query('status=="ok"')) == 217
assert a.query('status=="ok"').n.sum() == 1304585
d = read("independent")
assert (
    d.query('test=="plain"').robust.sum() == 10
    and d.query('test=="mode"').robust.sum() == 7
)
assert read("permutations").asStrong.item() == 22
assert read("season_permutations").asStrong.item() == 4720
assert len(read("leads")) == 498 and len(read("selection")) == 30
assert (~read("selection").known).sum() == 11
assert read("completeness").recordedEclipse.tolist() == [35, 29, 23]
g = read("coverage").query("fraction==0.01")
assert g.upperGap.max() < 0.09 and g.iloc[0].hours < 3.46
b = read("binary")
assert b.success.all() and b.offsetDays.min() > 0.71
assert read("repeat").iloc[0].repeats == 245 and read("repeat").deep.sum() == 0
assert read("nights").query('10380<=day<=10382 and band=="I"').targetN.sum() == 37
assert read("periods")["first"].min() > 118
assert read("tesslog").query('status=="ok"').n.sum() == 259289
assert len(read("selection").merge(read("fields"), on="name")) == 30
assert len(read("neighbours")) and read("neighbours").sep.min() < 0.12
assert read("residual_check").query("pc==4 and neighbours==19").signal.item() > 5.9
a = read("alias_trials").iloc[0]
assert (a.trials, a.twoOrMore, a.asStrong) == (5324, 800, 69)
peak = read("alias_peaks").iloc[0]
assert (
    peak.grid == 3036
    and peak.n == 2
    and np.isclose(peak["tail"], a.asStrong / a.panels)
)
e = read("alias_evidence").query("grid==3036")
assert set(e.sector) == {2, 39}
s = read("shape").iloc[0]
np.testing.assert_allclose(
    e.expected, s.center + e.cycle * peak.period, atol=2e-6, rtol=0
)
z = read("ingress").query('span==5 and type=="loss"').sort_values("sector")
a, b = z.halfTime
p = b - a
edges = read("edges").set_index("quantity").fit
assert abs(p - edges.spacing) < 1e-6
assert abs(b + p - s.center + s.flatHalf + s.ingress / 2 - edges.minusOGLE) < 1e-6
assert abs(edges.minusOGLE * 1440 - 81.16) < 0.02
h = read("history").query("cycle==-7").iloc[0]
assert abs(b - 6 * p + s.flatHalf + s.ingress / 2 - h.center) < 1e-6
assert abs(h.nearest - h.center - h.offset) < 1e-6
assert abs(h.magLoss) < 0.003 and h.magErr == 0.006
v = read("variations")
assert len(v) == 12 and v.o2004minusCenter.abs().max() < 0.36
assert read("localize").offset.max() < 0.16
w = read("widegaps").query('status=="ok"')
assert len(w) == 27 and set(w.nlargest(2, "weighted").sector) == {2, 39}
assert read("missed").iloc[0].min3to30 == 37
assert read("divisors").query('band=="4I" and divisor>1').contradicted.min() >= 2
d = read("recovery")
assert (
    d.trials.sum() == 45000
    and d.iloc[7].found == 2859
    and d.iloc[7].foundSampled == 2781
)
assert read("totals").iloc[0].observations == 148355917
assert read("shapes").set_index("mode").loc["dark", "rms"] > 0.0058
assert read("sharedshape").query("not shared").duration2.min() > 0.6
assert read("gaia_models").source_id.item() == 4661263169558499840
assert "TIC 40344898" in read("identifiers").id.values
assert len(read("bibliography")) == 8
from pathlib import Path
import re

for f in Path(".").glob("*.md"):
    for href in re.findall(r"\]\(([^() ]+)\)", f.read_text()):
        if not href.startswith("https://"):
            assert Path(href).exists(), href
print("All release checks passed.")
z = read("unlabelled").set_index("case")
key = read("key").set_index("case")
assert len(z) == 12
assert (
    z.drop(columns="noise").div(z.noise, axis=0).gt(4).sum(axis=1) == key.hits
).all()
assert set(key.name).isdisjoint(read("field_top").name)
print("Workbook checks passed.")
