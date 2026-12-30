"""Between-reduction transfer, with sign symmetry at the level of whole quarters."""

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.stats import false_discovery_control

from clock_basis import coords, predict_time
from differential import matching
from obtain import D
from waveform import residual


def quarter_starts():
    q = pd.read_csv("products.csv")
    out = {}
    for r in q[(q.kic == 11013201) & q.file.str.endswith("llc.fits")].itertuples():
        with fits.open(D / r.file) as f:
            out[r.quarter] = np.nanmin(f[1].data["TIME"])
    return [out[i] - 0.08 for i in range(1, 18)]


def for_each():
    g, meta = matching()
    selected = pd.read_csv(D / "matched.csv").set_index("koi")
    B = np.load(D / "clock.npy")
    edges = quarter_starts()
    for k, d in g[g.KOI.isin(selected.index)].groupby("KOI"):
        d = d[(d.e_r < 10 * np.median(d.e_r)) & (d.e_h < 10 * np.median(d.e_h))]
        n, t, R, H, er, eh, tr = (
            d[["epoch", "t_h", "y_r", "y_h", "e_r", "e_h", "t_r"]].to_numpy().T
        )
        s = meta.loc[k]
        phase = np.interp(t, predict_time(B, coords(s.ra, s.dec)), B[:, 0]) % 1
        q = np.digitize(t, edges)
        assert q.min() >= 1 and q.max() <= 17 and len(n) == selected.loc[k, "n"]
        yield (
            k,
            selected.loc[k],
            {
                "n": n,
                "t": t,
                "R": R,
                "H": H,
                "e": np.hypot(er, eh),
                "tr": tr,
                "dif": R - H + 1440 * (tr - t),
                "phase": phase,
                "q": q,
            },
        )


def design(t, e, p, d):
    inv = 1 / np.maximum(e, 0.5 * np.median(e))
    X = np.column_stack([np.ones(len(t)), t - np.mean(t)]) * inv[:, None]
    F = np.column_stack([np.sin(2 * np.pi * p), np.cos(2 * np.pi * p)]) * inv[:, None]
    return residual(X, F), residual(X, d * inv)


def quarter_stat(info):
    t, e, q, y, p = [info[k] for k in ("t", "e", "q", "dif", "phase")]
    G = np.zeros((17, 2))
    M = np.zeros((2, 2))
    for j in range(1, 18):
        h = q == j
        if h.sum() < 4:
            continue
        A, b = design(t[h], e[h], p[h], y[h])
        G[j - 1] = A.T @ b
        M += A.T @ A
    w, V = np.linalg.eigh(M)
    if min(w) < 1e-11:
        return np.zeros((17, 2))
    return G @ ((V * w**-0.5) @ V.T)


def transfer_fit(s, skip=None):
    # Predict the Rowe-minus-Holczer discrepancy, using expected Holczer timestamps.
    t, e, q, y, p = [s[k] for k in ("t", "e", "q", "dif", "phase")]
    train = t < 1080 if skip is None else q != skip
    A, b = design(t[train], e[train], p[train], y[train])
    coef = np.linalg.lstsq(A, b, rcond=None)[0]
    return coef


def validation(k, row, info):
    a, b = transfer_fit(info)
    t = info["t"]
    q = info["q"]
    p = info["phase"]
    late = t >= 1080
    C = np.column_stack([np.sin(2 * np.pi * p), np.cos(2 * np.pi * p)])
    pred = C @ np.array([a, b])
    loo = pred.copy()
    for j in np.unique(q):
        loo[q == j] = C[q == j] @ transfer_fit(info, j)
    result = {
        "kic": row.kic,
        "koi": k,
        "name": row.planet,
        "matched": len(t),
        "late": late.sum(),
        "trained_sin_s": 60 * a,
        "trained_cos_s": 60 * b,
        "trained_amp_s": 60 * np.hypot(a, b),
    }
    for name, obs in [("disagreement", info["dif"]), ("rowe", info["R"])]:
        Z = np.column_stack((np.ones_like(t), t - 850.0))
        r = residual(Z[late], obs[late])
        r1 = residual(Z[late], obs[late] - pred[late])
        result[name + "_late_before_s"] = 60 * np.std(r)
        result[name + "_late_after_s"] = 60 * np.std(r1)
        result[name + "_loo_before_s"] = 60 * np.std(residual(Z, obs))
        result[name + "_loo_after_s"] = 60 * np.std(residual(Z, obs - loo))
    # Keep the observed discrepancy available for calibration review.
    y = residual(np.column_stack([np.ones_like(t), t - 850]), info["dif"])
    g = pd.DataFrame(
        {
            "koi": k,
            "epoch": info["n"].astype(int),
            "q": q,
            "phase": p,
            "delta_s": 60 * y,
            "train_prediction_s": 60 * pred,
            "leave_q_s": 60 * loo,
        }
    )
    return result, g


def main():
    bank = []
    rows = []
    preds = []
    series = []
    saved = []
    for k, r, info in for_each():
        G = quarter_stat(info)
        bank.append(G)
        rows.append(
            {
                "kic": r.kic,
                "koi": k,
                "planet": r.planet,
                "n": r.n,
                "represented": sum(np.sum(G * G, axis=1) > 0),
                "screen": r.success,
            }
        )
        saved.append((k, r, info))
    # All 2^16 combinations up to global reversal, including degenerate cases.
    N = 1 << 16
    sign = np.ones((N, 17))
    sign[:, 1:] = 1 - 2 * ((np.arange(N)[:, None] >> np.arange(16)[None, :]) & 1)
    M = np.stack(bank, axis=1)
    v = np.sum(M.sum(axis=0) ** 2, axis=1)
    hits = np.zeros_like(v)
    for l in range(0, N, 512):
        z = sign[l : l + 512] @ M.reshape(17, -1)
        power = z[:, ::2] ** 2 + z[:, 1::2] ** 2
        hits += np.sum(power >= v - 1.0e-8, axis=0)
    a = pd.DataFrame(rows)
    a["exceed"] = hits.astype(int)
    a["p"] = hits / N
    a["p_bonf"] = np.minimum(1, a.p * len(a))
    a["q_bh"] = false_discovery_control(a.p)
    a.to_csv("quarter_null.csv", index=False, float_format="%.7g")
    print(a.nsmallest(20, "p").to_string(index=False))
    for (k, r, info), bn in zip(saved, a.p_bonf):
        if r.success or r.tag or bn < 0.05:
            x, s = validation(k, r, info)
            x.update(screen=bool(r.success), p_bonf=bn)
            preds.append(x)
            if r.success:
                series.append(s)
    x = pd.DataFrame(preds)
    print(
        x[
            [
                "koi",
                "name",
                "trained_amp_s",
                "disagreement_late_before_s",
                "disagreement_late_after_s",
                "rowe_late_before_s",
                "rowe_late_after_s",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )
    x.to_csv("transfer.csv", index=False, float_format="%.8g")
    d = pd.concat(series)
    d[d.koi < 100].to_csv("clocks_a.csv", index=False, float_format="%.6g")
    d[d.koi >= 100].to_csv("clocks_b.csv", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
