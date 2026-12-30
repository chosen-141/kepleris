"""Independently recompute grouped depths, null counts, manifest totals and key controls."""

import argparse
import hashlib
import json
from pathlib import Path
from xml.etree import ElementTree

import numpy as np
import pandas as pd


def check():
    manifest = pd.read_csv("manifest.csv")
    assert (
        len(manifest) == 78
        and manifest.file.nunique() == 78
        and int(manifest.new.sum()) == 60
    )
    assert manifest.sha256.str.fullmatch("[a-f0-9]{64}").all()
    counts = json.loads(Path("counts.json").read_text())
    for (new, cad), frame in manifest.groupby(["new", "cadence"]):
        assert counts[("new_" if new else "prior_") + cad] == {
            "files": len(frame),
            "bytes": frame.bytes.sum(),
            "cadences": frame.total.sum(),
            "retained": frame.retained.sum(),
        }
    assert len(manifest.query("cadence=='TESS' and kic==11013201")) == 12
    assert manifest[manifest.new].bytes.sum() == 272045756
    # The two fixed Kepler templates predate the TESS retrieval.
    old = Path("../dynamics/shapes.csv")
    if old.is_file():
        assert (
            Path("frozen.csv").read_text().splitlines()
            == old.read_text().splitlines()[:3]
        )
    e = pd.read_csv("events.csv")
    df = pd.read_csv("holdout.csv")
    for fit in df.itertuples():
        E = e[
            (e.method == fit.method) & (e.cadence == fit.cadence) & (e.koi == fit.koi)
        ]
        w = E.white_se.to_numpy() ** -2
        z = w * E.depth.to_numpy()
        group, i = np.unique(E.group, return_inverse=True)
        g = np.bincount(i, z)
        h = np.bincount(i, w)
        depth = z.sum() / w.sum()
        dist = (z.sum() - g) / (w.sum() - h)
        se = (
            np.linalg.norm(g - h * depth)
            / w.sum()
            * np.sqrt(len(group) / (len(group) - 1))
        )
        np.testing.assert_allclose(
            [len(E), len(group), depth, se, min(dist), max(dist)],
            [fit.n, fit.groups, fit.depth, fit.group_se, fit.min_omit, fit.max_omit],
            rtol=2.0e-6,
        )
        if fit.method == "main" and fit.koi == 972.02 and fit.cadence == "TESS":
            signs = np.array(
                [[int(x) * 2 - 1 for x in f"{j:012b}"] for j in range(4096)]
            )
            assert (signs @ g >= g.sum() - 1.0e-10).sum() == 24
            assert abs(depth - 54.1314) < 0.001
    x = (
        pd.read_csv("vetoes.csv")
        .query("cadence=='TESS' and test=='target'")
        .set_index("method")
    )
    assert abs(x.loc["injected", "depth"] - x.loc["blind", "depth"] - 36.00) < 0.001
    ind = pd.read_csv("independent.csv")
    assert (
        len(ind) == 2
        and (ind.events == 29).all()
        and ind.phase_mix_p.between(0.02, 0.05).all()
    )
    col = pd.read_csv("column_events.csv")
    loc = pd.read_csv("localization.csv")
    for mask in ["core", "all"]:
        m = col[col["mask"] == mask].groupby("koi")[["moment", "depth"]].sum()
        delta = np.diff(m.moment / m.depth)[0]
        row = loc[
            (loc["mask"] == mask) & (loc.fit == "all") & (loc.train == "difference")
        ].iloc[0]
        assert abs(delta - row.center) < 1.0e-6 and row.q025 < 0 < row.q975
    g = pd.read_csv("neighbors.csv")
    assert g.source_id.iloc[1] == 2119765376478022272
    p = pd.read_csv("pixel_response.csv")
    assert p[p.source_id == g.source_id.iloc[1]].displacement.min() > 1.29
    m = pd.read_csv("modes.csv")
    for r in pd.read_csv("leakage.csv").itertuples():
        subset = m[(m.stage == r.stage) & (m.cadence == r.cadence)]
        np.testing.assert_allclose(
            [subset.worst_ppm.sum(), subset.leakage_ppm.sum()],
            [r.bound, r.leak],
            atol=1.0e-5,
        )
    pred = pd.read_csv("predictions.csv").iloc[0]
    assert 17.7 < pred.gain_fixed < 17.8 and pred.improved == 7
    circ = (
        pd.read_csv("shapes.csv")
        .query(
            "method=='main' and cadence=='LC' and koi==972.02 and model=='koi' and rstar==1.55"
        )
        .iloc[0]
    )
    assert 0.95 < circ.rearth < 0.96 and 4.70 < circ.duration_hr < 4.72
    clock = (
        pd.read_csv("timing.csv")
        .query("method=='main' and koi==972.01 and mode=='combined'")
        .iloc[0]
    )
    assert abs(clock.period - 13.11896088446) < 1.0e-9
    cv = pd.read_csv("shape_delete.csv").query("method=='main'")
    assert len(cv) == 17 and (cv.withheld_gain > 0).sum() == 11
    assert 19.30 < cv.withheld_gain.sum() < 19.31
    annual = pd.read_csv("annual.csv").query("method=='main'")
    assert len(annual) == 5 and (annual.depth > 0).all() and annual.n.sum() == 30
    for f in Path(".").glob("*.svg"):
        assert f.stat().st_size < 140000
        assert ElementTree.parse(f).getroot().tag.endswith("svg")
    print(
        "Verified 78 product records, 18 grouped fits, all sector signs, injections, leakage, timing and location."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    opts = parser.parse_args()
    check()
    if opts.raw:
        from collect import D
        from inventory import check as raw_check

        raw_check(pd.read_csv("manifest.csv"))
        for source in ["sources", "context", "tess", "pixel_sources"]:
            for row in pd.read_csv(source + ".csv").query("bytes>0").itertuples():
                assert (
                    hashlib.sha256((D / row.file).read_bytes()).hexdigest()
                    == row.sha256
                ), row.file
        print("Verified all 78 photometry files and archived responses.")
