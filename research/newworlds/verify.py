"""Verify the frozen, published tables and optional raw input hashes."""

import sys
import pandas as pd
from pathlib import Path


def tab(name):
    return pd.read_csv(name + ".csv")


manifest = tab("files")
inv = tab("inventory")
assert inv.n.sum() == 737273 and inv.raw.sum() == 867128
assert set(inv.file) == set(manifest.file[manifest.file.str.endswith(".fits")])
assert inv.mission.value_counts().to_dict() == {"K": 88, "T": 27}
assert len(tab("screen0")) == 466
assert set(tab("targets").KOI) == set(tab("screen0").head(6).koi)
assert len(tab("others")) == 414 and len(tab("k13")) == 240
x = tab("edge_rates").query('name=="width"')
assert abs(x.query('control=="0.0"').slope).max() < 0.01
assert abs(x.query('control=="0.56"').slope - 0.56).max() < 0.015
assert len(tab("transfer_windows")) == 12
assert len(tab("timing")) == 36
assert len(tab("short")) == 4
assert all(z.stat().st_size < 125000 for z in Path(".").iterdir() if z.is_file())
a = tab("alias_delta")
assert len(a) == 20 and max(abs(a.mixed)) < 0.34
assert len(tab("chord")) == 6 and len(tab("late_times")) == 6
assert abs(tab("late_times").oc_ExoFOP).max() < 5.1
assert (tab("exact_rates").query('value=="width"').slope > 0).all()
if "--raw" in sys.argv:
    from fetch import replay

    replay()
print("Verified frozen tables")
