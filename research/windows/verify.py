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
print("All release checks passed.")
