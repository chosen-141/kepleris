"""Network-free integrity, consistency and independent numerical checks."""

import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(HERE / (name + ".csv"))


def check():
    c = read("cohort")
    f = pd.concat(pd.read_csv(p) for p in sorted(HERE.glob("files_*.csv")))
    assert c.kepid.nunique() == len(c) == 148 and c.prior.sum() == 92
    assert (
        f.file.nunique() == len(f) == 2573
        and f.sha256.str.fullmatch("[a-f0-9]{64}").all()
    )
    assert not (f.file.str[4:13].astype(int) != f.kic).any()
    assert f.origin.value_counts().to_dict() == {
        "previous": 1601,
        "download": 971,
        "cached": 1,
    }
    assert f.groupby("kic").size().eq(c.set_index("kepid").files.sort_index()).all()
    assert list(c[["cadences", "used", "local", "trials", "edge_trials"]].sum()) == [
        8485813,
        7661810,
        35582737,
        20057311,
        123468361,
    ]
    o = read("singles")
    assert o.z.min() >= 8 and o.sign.value_counts().to_dict() == {1: 93, -1: 103}
    assert o.groupby("sign").box.sum().to_dict() == {-1: 11, 1: 14}
    u = o[o.box & o.clean]
    assert len(u) == 2 and (u.sign > 0).all()
    assert set(u.kic) == {6521045, 8874090} == set(read("leads").kic)
    assert {
        r["kic"] for r in json.loads((HERE / "leads.json").read_text())["events"]
    } == set(u.kic)
    assert np.allclose(o.loss / o.se, o.z, rtol=2.0e-6)
    clocks = read("clocks")
    assert clocks["rank"].eq(1).sum() == 148 * 4
    assert np.allclose(
        clocks.score, np.minimum(clocks.fit_z, clocks.fit_drop + 2.5), atol=0.00005
    )
    q = clocks.query("split==1090 and test_n>0")
    assert (
        2.90 < q[q.sign == 1].test_z.max() < 2.91
        and 3.16 < q[q.sign == -1].test_z.max() < 3.18
    )
    B = read("benchmark")
    inj = B[B.kind == "inject"]
    assert len(inj) == 592 and len(B) == 659 and B.trials.sum() == 102484529
    assert (inj.clean <= inj.boxes).all() and (inj.boxes <= inj["flags"]).all()
    assert ((inj.clean > 0).groupby(inj.radius).sum().values == [44, 80, 91, 99]).all()
    assert (B.nulls == 0).all() and (B[B.kind != "inject"].score >= 8).sum() == 44
    s = read("stress")
    assert len(s) == 740 and s.groupby("kic").bk.nunique().eq(1).all()
    assert s.groupby("kind").clean.sum().to_dict() == dict(
        planet=99, rectangle=103, spsd=0, triangle=11, flare=0
    )
    ker = read("kernel")
    assert len(ker) == 2 * o.box.sum() and ker.converged.eq(1).all()
    assert np.allclose(ker.box_z**2 - ker.jump_z**2, ker.delta_chi2, atol=0.00001)
    assert (
        ker.loc[ker.groupby("kernel").delta_chi2.idxmax()]
        .t0.between(389.32, 389.33)
        .all()
    )
    # Re-estimate the Q4 exposure-integrated event directly from the included raw window.
    r = read("cadences").query("kic==6521045 and flag==0 and outside==1")
    x = (r.bk.to_numpy() - 389.3235) * 24 / 14.712228
    use = abs(x) < 1.8

    def primitive(a):
        v = np.minimum(0.5, abs(a))
        return np.sign(a) * (v - np.maximum(0, v - 0.465) ** 2 / 0.07)

    prof = 30 * (primitive(x + 1 / 60) - primitive(x - 1 / 60))
    L = np.column_stack([x * 0 + 1, x, x * x, prof])
    d = np.linalg.lstsq(L[use], r[["pdc", "sap"]].values[use], rcond=None)[0][-1]
    assert np.allclose(d, [306.81, 323.03], atol=0.02)
    z = (
        read("centroids")
        .query(
            'kic==6521045 and span==1.8 and reference=="quarter" and model=="corrected"'
        )
        .iloc[0]
    )
    assert (z["ge"], z.n) == (40, 280)
    assert read("repeats").query('model=="Kepler-100 e" and cycle!=0').pdc.max() < 110
    cond = read("conditional")
    assert len(cond) == 24 and cond.N.max() == 2**23
    full = cond[cond.N == 2**23]
    assert (
        len(full) == 12
        and full.ESS.min() > 750
        and full.radius50.between(2.99, 3.07).all()
    )
    assert np.allclose(
        read("sensitivity").groupby(["kernel", "orbit", "prior"]).mass.sum(), 1.0
    )
    # Independently verify the gap-edge intersection count.
    edges = read("edge_cadences")
    q = edges[(edges.period == 342.136) & (edges.cycle == -3)]
    visible = q[abs(q.bk - 223.697) < (11.47 / 24 + 0.02043365) / 2]
    assert visible.groupby("source").size().eq(5).all()
    g = read("gaps").query(
        'kic==5005121 and source!=kic and policy=="allSAP" and contact=="quoted" and start<=515.903 and stop>=515.903'
    )
    assert len(g) == 3 and g.start.max() < 515.803 and g.stop.min() > 516.003
    r = read("sector_windows").query("period==515.903 and sector==82").iloc[0]
    assert np.isclose(554.44 + r.cycle * r.period - 2167, r.BTJD) and (
        r.nominal,
        r.minimum,
        r.maximum,
    ) == (180, 86, 181)
    sky = read("scene199")
    neighbor = sky[sky.kic == 5113809].iloc[0]
    assert len(sky) == 148 and neighbor.variable == "VARIABLE"
    assert np.isclose(neighbor.ppm_equal, 733.993402 * (1 + 1 / neighbor.relative_flux))
    timing = read("clock199")
    assert np.allclose((timing.center - timing.near) * 24, timing.offset_h)
    assert len(read("published")) == 42
    d = read("desats")
    assert len(d) == 309 and d.loc[d.cadence != 13721, "pdc"].max() < 75
    assert read("wheel").flag.astype(int).map(lambda n: n & 32).eq(32).all()
    assert read("removed").query("guard_h == 4").pdc.between(287, 288).all()
    for n in ["evidence", "windows", "recovery"]:
        ET.parse(HERE / f"{n}.svg")
    for path in [HERE / "README.md", HERE / "METHODS.md"]:
        for local in re.findall(r"\]\(([^)]+)\)", path.read_text()):
            if not local.startswith(("http", "#")):
                assert (HERE / local.split("#")[0]).exists(), local
    print(
        "Sparse-transit checks passed for 148 systems and 1,332 artificial placements."
    )


def test_results():
    check()


if __name__ == "__main__":
    check()
