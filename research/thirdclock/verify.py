"""Offline consistency checks, with no archive access."""

import json

import numpy as np
import pandas as pd

from fetch import HERE


def data(name):
    return pd.read_csv(HERE / (name + ".csv"))


S = json.loads((HERE / "summary.json").read_text())
G = data("epochs")
K = data("events")
R = data("rapid")
assert len(G) == S["clean"] == 35 and S["gaia_rows"] == 40
j = G.FG.idxmin()
assert abs(G.primary_h[j] * 60 - S["offset_min"]) < 1e-6
assert G.BPrVFlag[j] == 1 and G.RPrVFlag[j] == 0
assert (
    abs(
        G.gaia_kernel.pow(2).max() / G.gaia_kernel.pow(2).sum()
        - data("influence").iloc[0].max_info
    )
    < 1.0e-7
)
assert K[K.type == "primary"].pdc.gt(0).sum() == 4
assert np.all(R.depth < 0) and len(R) == 6 and max(R.anywhere_max) < 71
assert S["clean_kepler"] == 1244 and data("fold").n.sum() == 1039
assert data("injections").recovered.tolist() == [3, 25, 56, 64, 64]
assert (
    sum((data("inputs").sha256 != "failed") & data("inputs").file.str.endswith(".fits"))
    == 1
)
assert (HERE / "test.svg").exists()
print("Verified Gaia and Kepler tables.")
