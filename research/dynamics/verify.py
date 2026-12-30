"""Check published products offline. Add --raw to validate the archived source bytes."""

import hashlib
import json
import os
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd

from translate import discrepancy

ROOT = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(ROOT / (name + ".csv"))


def verify():
    files = ["products", "clock_sources", "sources", "references", "literature"]
    cache = Path(os.environ.get("DYNAMICS", os.environ.get("D", "cache")))
    n = 0
    for name in files:
        g = read(name)
        valid = g[g.bytes > 0]
        assert valid.sha256.str.fullmatch("[a-f0-9]{64}").all()
        assert g.file.is_unique and g.url.str.startswith("https://").all()
        for row in valid.itertuples():
            n += 1
            if "--raw" in sys.argv:
                fn = cache / row.file
                assert fn.stat().st_size == row.bytes, fn
                assert hashlib.sha256(fn.read_bytes()).hexdigest() == row.sha256, fn
    assert n == 106
    for name in ["sampling", "pulsator", "neighbors"]:
        root = ET.parse(ROOT / (name + ".svg")).getroot()
        assert root.tag.endswith("svg")
    prod = read("products")
    assert (
        len(prod) == 36
        and prod.cadences.sum() == 139556
        and prod.retained.sum() == 113526
    )
    assert prod.groupby("kic").quarter.nunique().eq(18).all()
    inventory = json.loads((ROOT / "inventory.json").read_text())
    assert sum(v["raw"] for v in inventory.values()) == 2241087
    assert max(v["max_t_linear_res_min"] for v in inventory.values()) < 0.0012
    pop = (
        read("population")
        .query("model=='base' and field=='score' and group=='all'")
        .set_index("timings")
    )
    for tag, count in [("hol", 872), ("rowe", 1402)]:
        r = read(tag + "_signed")
        assert len(r) == count == pop.loc[tag, "comparisons"]
        assert r.kic.nunique() == pop.loc[tag, "hosts"]
        assert np.isclose(
            r.groupby("kic").score.mean().mean(), pop.loc[tag, "mean"], atol=1e-7
        )
        assert np.allclose(r.m / r.se, r.score, rtol=3e-6)
    free = read("free_counts").query("group=='all'")
    assert free.frequencies.sum() == 2882422 and free.events.sum() == 901296
    sam = read("sampling_counts")
    assert sam.query("method=='shifted'").success.max() == 2
    assert sam.query("method=='observed'").success.sum() == 14
    q = read("quarter_null")
    assert len(q) == 1277 and q.n.sum() == 173684 and q.kic.nunique() == 1065
    assert np.allclose(q.exceed / 65536, q.p)
    assert np.allclose(np.minimum(1, q.p * len(q)), q.p_bonf, atol=1.0e-6)
    first = q.p_bonf < 0.05
    assert first.sum() == 17 and q[first].n.sum() == 9710
    assert q.screen.sum() == 9 and np.sum(q.screen & first) == 8
    control = read("quarter_controls")
    assert (
        len(control) == 101
        and control.passed.iloc[0] == 17
        and control.passed.iloc[1:].max() == 1
        and control.passed.iloc[1:].sum() == 3
    )
    assert read("difference_rates").iloc[1:]["count"].max() == 0
    x = read("transfer").query("screen")
    assert (x.disagreement_late_before_s > x.disagreement_late_after_s).all()
    assert set(x.koi) == set(q[q.screen].koi)
    g = read("bary_grid")
    assert g.loc[g["mean"].idxmax(), "scale"] == 1.0
    assert np.isclose(g.loc[g.scale.eq(1), "mean"].iloc[0], 0.671966, atol=0.000002)
    cross = read("replications")
    assert len(cross) == 11 and (cross.shared > 0).sum() == 7
    winner = cross[(cross.R_late_gain > 0) & (cross.H_late_gain > 0)]
    assert len(winner) == 1 and winner.koi.iloc[0] == 1170.01
    check = read("candidate1739").query("baseline=='line'").set_index("tag")
    assert check.loc["rowe", "p_scan"] < 0.001 and check.loc["hol", "p_scan"] == 1.0
    table = read("models")
    assert set(table.koi) == set(q[q.screen | first].koi)
    z = pd.concat([read("clocks_a"), read("clocks_b")])
    assert len(z) == q[q.screen].n.sum()
    for c in table[table.screen].itertuples():
        data = z[z.koi == c.koi]
        assert abs(discrepancy(c.koi, c.first) - data.train_prediction_s.iloc[0]) < 0.02
        assert len(data) == c.n
    assert read("geometry").selected.sum() == 16
    weak = read("dynamical_injections").query("case=='weak'")
    assert (
        len(weak) == 16
        and weak["corr"].min() > 0.99999
        and np.max(abs(weak.slope - 1)) < 0.0011
    )
    p = read("koi972_response").set_index("series")
    assert (
        p.loc["raw_fit", "sine_min"] < -10 and abs(p.loc["clean_fit", "sine_min"]) < 0.2
    )
    assert len(read("koi972_clock")) == 82 and len(read("koi972_depths")) == 220
    inj = read("timing_injections")
    assert (
        len(inj) == 12
        and np.isclose(inj.frac.min(), 0.97799254)
        and np.isclose(inj.frac.max(), 1.1382211)
    )
    null = read("mutual_null").set_index("kic").loc[11013201]
    assert null.local_hits == 4339 and null.p_beat_over_grid > 0.9
    assert read("extra_search").periods.sum() == 1072060
    assert read("notch").query("test=='parent_difference'").clean_late.abs().max() < 3
    assert read("sham_depths").depth.idxmax() == 0
    print(
        "OK. Validated 1,277 comparisons, 18 phase models, injection checks, survey counts and figures."
    )
    if "--raw" in sys.argv:
        print("Verified all 106 input digests.")


if __name__ == "__main__":
    verify()
