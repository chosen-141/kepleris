"""Check the compact evidence tables without network or raw data."""

from pathlib import Path
import pandas as pd, numpy as np

D = Path(__file__).resolve().parent


def table(s):
    return pd.read_csv(D / (s + ".csv"))


def basic():
    inputs = table("inputs/products")
    assert inputs.file.is_unique and inputs.sha256.str.fullmatch("[0-9a-f]{64}").all()
    exp = table("exposures")
    assert exp.file.is_unique and set(exp.file) <= set(inputs.file)
    assert exp.groupby("mode").n.sum().to_dict() == dict(
        cut=65732, llc=55659, slc=466928, spoc=63712
    )
    assert set(exp.query("status=='overscan'").group) == {26, 81}
    assert table("geometry").n.sum() == 55671
    assert len(list((D / "pixels").glob("images*.csv"))) == 17
    sc = table("sc_flagged").query("signal=='B'")
    assert sc.n.sum() == 171 and len(sc) == 7 and (sc.quality > 0).all()
    assert table("recovery").n.sum() == 30595
    scores = table("fixed_scores")
    windows = table("fixed_events")
    for k in "ABCbcd":
        z = windows[(windows.target == k) & windows.keep]
        for mode in ["llc", "slc", "cut", "spoc", "preferred"]:
            if mode == "preferred":
                m = (z["mode"] == "spoc") | (
                    (z["mode"] == "cut") & (~z.q.isin([74, 75, 80, 82]))
                )
            else:
                m = z["mode"] == mode
            v = z[m]
            r = scores[(scores.dataset == mode) & (scores.target == k)].iloc[0]
            assert r.events == len(v)
            if len(v):
                np.testing.assert_allclose(
                    np.average(v.depth, weights=v.se**-2), r.depth, atol=1e-4
                )
    spatial = table("source_scores")
    records = pd.concat(
        [pd.read_csv(p) for p in (D / "pixels").glob("source_events*.csv")]
    )
    for r in spatial.itertuples():
        if r.component == "aperture":
            continue
        z = records[(records.signal == r.signal) & (records.model == r.model)]
        value = np.average(z[r.component], weights=z["err_" + r.component] ** -2)
        np.testing.assert_allclose(value, r.depth, atol=1e-4)
    comp = (
        table("crosscheck").query("signal=='B' and component=='companion_orth'").iloc[0]
    )
    assert comp.n == 27 and 24 < comp.upper95 < 26
    compare = pd.concat([pd.read_csv(p) for p in (D / "inputs").glob("control*.csv")])
    assert compare.file.is_unique and compare.sha256.str.fullmatch("[0-9a-f]{64}").all()
    assert len(compare) == 695 and compare.kic.nunique() == 41
    assert (
        compare.used.sum() == 2323715
        and compare.query("same_channel").coincident.sum() == 2033585
    )
    c = (
        table("controls_stack")
        .query("group=='both' and series=='median' and signal=='B'")
        .iloc[0]
    )
    assert c.events == 27 and abs(c["mean"]) < 1
    prior = table("inputs/crossmatches")
    assert len(prior) == 6 and prior.sha256.str.fullmatch("[0-9a-f]{64}").all()
    print(
        len(inputs) + len(compare) + len(prior),
        "product and catalog records. Fixed, spatial, exposure and control checks passed.",
    )


def blind():
    results = table("blind")
    assert len(results) == 39 * 6
    assert set(results.width) == {5, 10, 12} and set(results.sign) == {-1, 1}
    assert results.groupby(["kic", "width"]).trials.nunique().eq(1).all()
    target = results.query("width==12 and kic==9146018 and sign==1").iloc[0]
    assert abs(target.period - 33.34) < 0.0001
    assert results.query("sign==1").trials.sum() == 3044718519
    assert len(table("correlated")) == 240 and len(table("unmasked")) == 228
    null = table("null5984")
    full = table("null_restored5984")
    reference = null.query("tag=='original' and sign==1").iloc[0]
    alt = null.query("tag=='restored' and sign==1").iloc[0]
    test = null[null.tag.str.startswith("flip")]
    assert len(test) == 128 and len(full) == 64
    assert (test.query("sign==1").normalized >= reference.normalized).sum() == 17
    assert (test.groupby("tag").normalized.max() >= reference.normalized).sum() == 24
    assert (full.query("sign==1").normalized >= alt.normalized).sum() == 2
    assert (full.groupby("tag").normalized.max() >= alt.normalized).sum() == 7
    assert list(test.q_signs.head(64)) == list(full.q_signs)
    assert table("filtered5984").query("model=='raw'").positive.iloc[0] == 30
    assert table("catalog_match").query("kic==9145984").within_60as.sum() == 0
    print(
        int(results.query("sign==1").trials.sum()),
        "distinct grid cells, each for both signs.",
    )
    controls = results[results.kic != 9146018]
    for sign in [1, -1]:
        a = controls[controls.sign == sign]
        for stat in ["normalized", "worst_delete_one"]:
            print(
                stat,
                sign,
                "stars beating B",
                a[a[stat] >= target[stat]].kic.nunique(),
                "of",
                a.kic.nunique(),
            )


if __name__ == "__main__":
    import sys

    basic()
    if "basic" not in sys.argv:
        blind()
