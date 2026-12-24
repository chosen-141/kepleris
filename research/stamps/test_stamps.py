"""Run offline checks on the released numerical evidence, plus algorithm recovery."""

from pathlib import Path
import json, sys
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent


def table(name):
    return pd.read_csv(BASE / (name + ".csv"))


def test_inventory():
    d = table("tiles")
    assert d.sha256.is_unique and d.groupby("q").size().tolist() == [28, 9, 20, 11, 11]
    assert (d.ntime * d.npix).sum() == 484616000
    assert len(table("periodic")) == 210
    assert len(table("shortlist")) == 76
    assert table("boxes").groupby("sign").size().to_list() == [56, 372]
    assert (
        table("iris_spectra").n.sum() == 13708874 and len(table("iris_receipts")) == 240
    )
    assert (table("iris_receipts").n > 0).all()


def test_positions():
    S = table("validation")
    C = table("candidates")
    assert len(S) == 22 and S[S.q.isin([4, 13])].shape[0] == 10
    assert (S[S.q > 1][["null_1d", "null_3d"]] == 0).all().all()
    for p in C.itertuples():
        q = S[S.label == p.label]
        assert np.isclose(q.sep_pub.median(), p.median_sep_published_as)
        if p.label != "6791-42":
            assert (q.sep_near < 0.24).all() and (q.sep_near < q.sep_pub).all()
        else:
            assert (q.sep_pub > 1.28).all()
    F = table("frequencies").query("k==2")
    np.testing.assert_allclose(F.period, C.trial_period_d, atol=2e-10)
    assert (
        len(table("literature6819/summary")) == 30
        and len(table("literature6791")) == 46
    )


def test_alternating():
    D = table("direct")
    assert (
        D[D.parity == 2].events.sum() == 1316 and D[D.parity != 2].events.sum() == 1316
    )
    W = D.pivot(index="q", columns="parity", values="core_loss")
    assert (W[0] > W[1]).all() and D[["north", "east"]].min().min() > 0
    assert table("injection").n.sum() == 5376
    assert table("common").gaia.nunique() == 12


def test_ground():
    assert table("warp_frames").shape[0] == 125
    assert (
        len(table("epochs")) == 63 and len(table("epochs").query("keep and mid")) == 6
    )
    assert (table("ps_stack").resid > 0).all()
    T = table("circle")
    assert T.angle.iloc[T.target.argmax()] == 0
    assert len(table("priority/gaia_fold")) == 46
    assert 0.85 < table("priority/gaia_period").correlation.iloc[0] < 0.86


def test_web():
    records = json.loads((BASE / "../../docs/centers.json").read_text())
    assert len(records) == 5
    for r in records:
        assert len(r["fold"]) == 80 and len(r["q"]) == len(r["dx"]) == len(r["dy"])
        assert isinstance(r["pub"], str) and len(r["pub"]) == 19
        assert np.isfinite(r["fold"]).all()


def test_localization():
    sys.path.insert(0, str(BASE))
    try:
        from localize import psf, image

        yy, xx = np.mgrid[-4:5, -4:5]
        t = np.arange(750) / 48
        z = np.cos(2 * np.pi * t * 1.5 + 0.62)
        D = np.exp(-0.5 * ((xx + 0.17) ** 2 + (yy - 0.42) ** 2) / 0.64**2)
        A = z[:, None, None] * D
        phi = image(t, A, 1.5, z)
        x, y, w, e = psf(xx, yy, phi, np.isfinite(D))
        np.testing.assert_allclose([x, y, w], [-0.17, 0.42, 0.64], atol=1e-5)
    finally:
        sys.path.pop(0)
