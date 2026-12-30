"""Offline consistency checks, optional check of local archive hashes, and machine-readable summary."""

import hashlib
import json
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd


def read(name):
    return pd.read_csv(Path(__file__).absolute().parent / (name + ".csv"))


def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def check():
    here = Path(__file__).absolute().parent
    i = read("inventory")
    assert len(i) == i.sha256.nunique() == 155
    assert all(len(x) == 64 for x in i.sha256)
    for k, g in i.groupby("source"):
        src = read(k).set_index("file")
        assert all(
            src.loc[r.file, "sha256"] == r.sha256
            and src.loc[r.file, "url"].startswith("https://")
            for r in g.itertuples()
        )
    if "--raw" in sys.argv:
        root = Path(os.environ["K100"])
        for r in i.itertuples():
            assert digest(root / r.file) == r.sha256
    count = i.groupby("kind").size().to_dict()
    assert count == {
        "LC": 60,
        "SC": 44,
        "LC_pixels": 21,
        "SC_pixels": 1,
        "PRF": 1,
        "TESS": 28,
    }
    m = read("scmonths").query("sign==1")
    assert len(m) == 44 and m.cadences.sum() == 1842510
    z = (
        read("edge")
        .query("flux=='sap' and window==0.77 and include_bits==8320 and fixed_min==0")
        .iloc[0]
    )
    assert 304 < z.depth_ppm < 315
    e = (z.ingress_bkjd + z.egress_bkjd) / 2
    duration = 24 * (z.egress_bkjd - z.ingress_bkjd)
    boot = read("bootstrap")
    assert len(boot) == 400 and abs(e - boot.t0.median()) < 0.004
    c = read("real_transits")
    r = c.query("name=='Q4 event'").iloc[0]
    other = c.query("name!='Q4 event'")
    assert np.max(abs(c.wing - c.wingfrac * c.total - c.residual)) < 0.001
    assert len(other) == 316 and other.residual.min() > r.residual
    assert np.isclose(r.total - r.wing, r.central, atol=0.001)
    s = read("spatial").query("event==389.319 and corr")
    assert len(s) == 8 and s.residual.max() < -85
    for f in ["pixels", "spix"]:
        u = read("map_" + f).query("aperture")
        d = s[(s.file == f + ".fits.gz") & (s.span == 0.77)].iloc[0]
        assert abs(u.loss_ppm.sum() - d.sum_ppm) < 0.01
        assert abs(u[u.x != 4].loss_ppm.sum() - d.wings_ppm) < 0.01
    b = read("injection").query("sample=='all'").set_index("mode")
    assert (
        b.n.sum() == 11196
        and b.loc["pure", "n_lower"] == 3
        and b.loc["step", "n_lower"] == 1516
    )
    step = read("jumps").query("name=='large_step'")
    frac = np.median(step.wing / step.total)
    h = (r.wing - frac * r.total) / (r.wingfrac - frac)
    assert abs(read("mixture").iloc[-1].implied_stellar_ppm - h) < 0.01
    a = read("aliases")
    v = a.query("kic==4067925 and period==342.136 and cycle==-3").iloc[0]
    assert v.touching == 5 and abs(v.epoch - 223.697) < 1e-6
    assert a.query("kic==5005121 and period==515.903").touching.sum() == 0
    q = read("first_windows").query("mask=='sap'")
    low = q.groupby("kic").lo.min().to_dict()
    assert (
        abs(low[4067925] - 559.20757646) < 1e-6
        and abs(low[5005121] - 515.78477719) < 1e-6
    )
    shoulder = read("shoulder")
    assert len(shoulder) == 18 and shoulder.log_ratio.max() < -2
    lr = (
        shoulder.query("flux=='pdc' and window==.81 and mode=='free'").iloc[0].log_ratio
    )
    t = read("tess")
    assert len(t) == 28 and len(read("field_test")) == 140
    assert len(read("alias199")) == 80
    assert set(read("inventory").kic) == {
        4067925,
        5005121,
        5113822,
        6442340,
        6521045,
        8874090,
        12406749,
    }
    result = dict(
        fits_analyzed=count,
        previous_lc_file="kplr005005121-2009166043257_llc.fits",
        incremental_LC=59,
        bytes_analyzed=int(i.bytes.sum()),
        rows_per_product_type=i.groupby("kind").rows.sum().to_dict(),
        KIC6521045=dict(
            interpretation="Strongly favor instrumental loss in the central column. Physical cause unresolved.",
            SC_mid_bkjd=e,
            SC_duration_halfdepth_h=duration,
            SC_aperture_loss_ppm=z.depth_ppm,
            LC_total_ppm=r.total,
            LC_wing_measured_ppm=r.wing,
            LC_wing_expected_ppm=r.total * r.wingfrac,
            LC_mismatch_ppm=r.residual,
            control_events=len(other),
            comparably_negative_stellar_injections=int(b.loc["pure", "n_lower"]),
            injection_trials=int(b.loc["pure", "n"]),
            step_wing_fraction=frac,
            conditional_stellar_ppm=h,
        ),
        earliest_full_gap_SAP_days=low,
        KIC4067925_gap_predicted_likelihood_ratio=float(np.exp(lr)),
        tess_sampled_cadences=int(t.cadences.sum()),
        tess_test_centers=int(read("tess_control").n.sum()),
    )
    if "--record" in sys.argv:
        (here / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        rows = [
            (f.name, digest(f))
            for f in sorted(here.iterdir())
            if f.is_file()
            and f.suffix in {".csv", ".json", ".svg", ".py", ".md"}
            and f.name != "release.csv"
        ]
        pd.DataFrame(rows, columns=["file", "sha256"]).to_csv(
            here / "release.csv", index=False
        )
    else:
        for x in read("release").itertuples():
            assert digest(here / x.file) == x.sha256, x.file
        assert json.loads((here / "result.json").read_text()) == json.loads(
            json.dumps(result)
        )
    print(json.dumps(result, indent=2))
    print("Checks passed")


if __name__ == "__main__":
    check()
