"""Offline checks over the archived tables. Run restore.py for FITS verification."""

import json
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(here / (name + ".csv"))


def main():
    C = read("cohort")
    counts = read("counts")
    assert C.kepid.nunique() == len(C) == 133
    assert set(C.kepid.iloc[:60]) == set(counts.kic)
    assert counts[["files", "clean", "train", "check", "trials"]].sum().tolist() == [
        1032,
        3486213,
        2076849,
        1001036,
        12346908,
    ]
    pr = pd.concat([read("products0"), read("products1")])
    assert pr.file.str.endswith("_llc.fits").all()
    assert pr.file.nunique() == pr.sha256.nunique() == len(pr) == 1032
    assert (
        pr.groupby(pr.file.str[4:13].astype(int)).size().to_dict()
        == counts.set_index("kic").files.to_dict()
    )
    old = read("../full/systems")
    assert not (set(old.sha256) & set(pr.sha256))
    assert not (set(old.file.str[4:13].astype(int)) & set(C.kepid))
    F = read("followup")
    follow = F[(F.sha256 != "failed") & F.file.str.endswith(".fits")]
    assert set(read("coverage192").file) == set(follow.file)
    allf = pd.concat([pr, follow])
    assert len(allf) == allf.file.nunique() == allf.sha256.nunique()
    assert allf.sha256.str.match("[0-9a-f]{64}$").all()
    print(len(allf), "distinct FITS products")
    R = read("repeat")
    assert len(R) == 29 and R.kic.nunique() == 6
    for sign, name, passed in [(1, "dips", 15), (-1, "peaks", 14)]:
        S = read(name)
        assert len(S) == 360 and S["repeat"].sum() == passed
        assert (S.groupby("kic").size() == 6).all()
        assert set(zip(S[S["repeat"]].kic, S[S["repeat"]]["rank"])) == set(
            zip(R[R.sign == sign].kic, R[R.sign == sign]["rank"])
        )
    for kind, n, hit, succeeded in [
        ("known", 59, 51, 50),
        ("1", 58, 24, 19),
        ("1.5", 58, 47, 45),
        ("2", 58, 52, 52),
    ]:
        T = read("bench" + kind)
        assert (len(T), sum(T["rank"] > 0), sum(T.recovered)) == (n, hit, succeeded)
        assert (
            ((T["rank"] > 0) & (T.local_pass == 1)) == T.recovered.astype(bool)
        ).all()
    maxs = read("maxima")
    assert len(maxs) == 360
    assert all(maxs.groupby("sign").trials.sum() == 4608829662)
    rank = read("rank")
    assert len(rank) == 120 and len(rank.drop_duplicates(["kic", "sign"])) == 120
    b = rank.query("kic==9146018 and sign==1").iloc[0]
    assert rank["omit"].max() == b["omit"]
    print(
        "Stronger after scaling",
        rank[rank.scaled > b.scaled].groupby("sign").size().to_dict(),
    )
    flagged = read("holdout")
    assert len(flagged) == 120
    main = flagged.query("kic==9146018 and rank==3").iloc[0]
    assert main.quarters == 4 and main["ge"] == 2
    assert abs(read("family").iloc[1].independent - 0.763825264) < 1e-6
    W = read("wild192")
    assert W.pattern.nunique() == 129 and W.n.nunique() == 1
    assert abs(W.dip.iloc[0] - 7.46953166) < 1e-6 and W.pattern.iloc[0] == 0
    print(
        "Randomized comparisons",
        (W[["dip", "rise"]].iloc[1:] >= W.dip.iloc[0]).sum().to_dict(),
    )
    F = read("fits192")
    for s in "ABC":
        obj = F[(F.signal == s) & (F.fit == "fixed")].iloc[0]
        v = read("influence" + s)
        assert obj.n == len(v) and obj.positive == (v.num > 0).sum()
        np.testing.assert_allclose(v.num.sum() / v.den.sum(), obj.depth, rtol=1.0e-6)
    epochs = read("audit_cadence192")
    for r in read("summary_cadence192").itertuples():
        v = epochs[(epochs.group == r.group) & (epochs.target == r.target)]
        assert len(v) == r.touched and v.usable.sum() == r.usable
        if r.usable:
            np.testing.assert_allclose(v[v.usable].pdc.mean(), r.pdc, rtol=1.0e-6)
    j = json.loads((here / "competition192.json").read_text())
    assert [j["ephemerides"], j["above"], j["below"]] == [1670819, 124, 176]
    T = read("timing")
    assert len(T) == 46 and (T.iloc[:10].cosine < 0).sum() == 9
    assert (T.iloc[:10][["inner_gain", "outer_gain"]] > 0).all().all()
    assert len(read("transit82")) == 26
    assert abs(read("aliases82").iloc[3].period_d - 75.68) < 0.02
    for name in ["profiles192", "timing82"]:
        assert ET.parse(here / f"{name}.svg").getroot().tag.endswith("svg")
    print("Offline checks passed.")


if __name__ == "__main__":
    main()
