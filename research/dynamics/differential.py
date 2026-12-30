"""At shared events, regress the inter-reduction clock difference on LC phase."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from clock_basis import coords
from free_search import metadata
from obtain import D
from sample import readtimings
from sampling import project
from waveform import residual


def matching():
    meta = metadata().set_index("KOI")
    h = readtimings("hol")[1]
    r = readtimings("rowe")[1]
    frames = []
    for a in [r, h]:
        a = a[a.KOI.isin(meta.index)].copy()
        a["p"] = a.KOI.map(meta.p)
        a["epoch"] = (
            np.rint((a.t - a.KOI.map(meta.t0)) / a.p).fillna(-100000).astype(int)
        )
        a = a[(a.epoch > -2000) & ~a.duplicated(["KOI", "epoch"], keep=False)]
        frames.append(a)
    x = frames[0].merge(
        frames[1], on=["KOI", "epoch"], suffixes=("_r", "_h"), validate="one_to_one"
    )
    x = x[(abs(x.t_r - x.t_h) < 0.05 * x.p_h) & (x.t_h > 131.52) & (x.t_h < 1590.99)]
    return x, meta


def slopes(n, t, y, e, phi):
    X = np.column_stack([np.ones(len(t)), t - 850])
    F = np.column_stack((np.sin(2 * np.pi * phi), np.cos(2 * np.pi * phi)))
    inv = 1 / np.maximum(e, 0.5 * np.median(e))
    A = residual(X * inv[:, None], F * inv[:, None])
    w = residual(X * inv[:, None], y * inv)
    beta = np.linalg.lstsq(A, w, rcond=1.0e-8)[0]
    r = w - A @ beta
    b = np.linalg.pinv(A.T @ A)
    C = (A.T * r) @ (A * r[:, None])
    V = b @ C @ b * len(n) / (len(n) - 4)
    se = np.sqrt(np.diag(V))
    if np.linalg.cond(b) > 1e9:
        return [np.nan] * 5
    return [
        *beta,
        *se,
        np.linalg.norm(A @ beta) / max(1, np.linalg.norm(r) / np.sqrt(len(n) - 4)),
    ]


def run():
    events, meta = matching()
    B = np.load(D / "clock.npy")
    alt = np.r_[-np.arange(1, 51), np.arange(1, 51)] * 0.00987
    df = pd.read_csv("sampling_cases.csv")
    cases = set(df[df.success].koi)
    hits = []
    recovered = []
    special = []
    for label, g in events.groupby("KOI"):
        if len(g) < 36:
            continue
        m = meta.loc[label]
        t, n, a, b, er, eh, tr, th = (
            g[["t_h", "epoch", "y_r", "y_h", "e_r", "e_h", "t_r", "t_h"]].to_numpy().T
        )
        good = (er < 10 * np.median(er)) & (eh < 10 * np.median(eh))
        t, n, a, b, er, eh, tr, th = [x[good] for x in (t, n, a, b, er, eh, tr, th)]
        split = t < 1080
        if min(sum(split) - 24, sum(~split) - 12) < 0:
            continue
        # Use predicted Holczer event centers, independent of individual observed-minus-calculated offsets.
        sky = coords(m.ra, m.dec)
        s = t.copy()
        for _ in range(2):
            s = t - sum(
                np.interp(s, B[:, 1], B[:, l + 2]) * v for l, v in enumerate(sky)
            )
        phase = np.interp(s, B[:, 1], B[:, 0])
        ang = np.column_stack(
            [phase, phase[:, None] + (t[:, None] - 860) * alt[None, :]]
        )
        delta = (tr - th) * 1440 + a - b
        e = np.hypot(er, eh)
        fit = project(n, delta, e, 2 * np.pi * (ang % 1), split)
        hits.append(fit["success"])
        out = {
            "kic": m.kepid,
            "koi": label,
            "planet": m.kepler_name,
            "n": len(n),
            "tag": label in cases,
            "period": m.p,
            "depth": m.koi_depth,
        }
        out.update({k: v[0] for k, v in fit.items()})
        for z, c, j in [("diff", delta, e), ("rowe", a, er), ("hol", b, eh)]:
            vals = slopes(n, t, c, j, phase % 1)
            out.update(
                {
                    z + "_" + k: v
                    for k, v in zip(["sin", "cos", "e_sin", "e_cos", "norm"], vals)
                }
            )
        recovered.append(out)
        if label in cases or fit["success"][0]:
            X = np.column_stack((np.ones_like(t), t - t.mean()))
            N = residual(X, np.column_stack((delta, a, b)))
            for k, z in enumerate(["diff", "rowe", "hol"]):
                bins = (phase % 1 * 15).astype(int)
                for l in np.unique(bins):
                    ix = bins == l
                    special.append(
                        {
                            "koi": label,
                            "series": z,
                            "center": (l + 0.5) / 15,
                            "n": sum(ix),
                            "mean": N[ix, k].mean(),
                            "scatter": N[ix, k].std(),
                            "median": np.median(N[ix, k]),
                        }
                    )
    v = pd.DataFrame(recovered)
    v.to_csv(D / "matched.csv", index=False, float_format="%.8g")
    top = v[v.success | v.tag | (v.diff_norm > 6)].sort_values(
        "diff_norm", ascending=False
    )
    cols = [
        "koi",
        "planet",
        "n",
        "tag",
        "success",
        "early_z",
        "late_z",
        "gain",
        "phase_cos",
        "diff_sin",
        "diff_cos",
        "diff_e_sin",
        "diff_e_cos",
        "diff_norm",
        "rowe_norm",
        "hol_norm",
    ]
    print(top[cols].head(21).round(3).to_string(index=False))
    top.to_csv("difference.csv", index=False, float_format="%.7g")
    h = np.asarray(hits)
    cnt = {
        "pairs": len(v),
        "events": v.n.sum(),
        "stars": v.kic.nunique(),
        "passed": h[:, 0].sum(),
        "selected_measured": sum(v.tag),
        "selected_pass": sum(v.tag & v.success),
        "max_artificial": h[:, 1:].sum(axis=0).max(),
        "mean_artificial": h[:, 1:].sum(axis=0).mean(),
    }
    print(cnt)
    pd.DataFrame({"offset": np.r_[0, alt], "count": h.sum(axis=0)}).to_csv(
        "difference_rates.csv", index=False, float_format="%.6g"
    )
    Path("cross_checks.json").write_text(
        json.dumps(cnt, indent=2, default=lambda x: x.item()) + "\n"
    )
    pd.DataFrame(special).to_csv(
        "difference_phase.csv", index=False, float_format="%.7g"
    )


if __name__ == "__main__":
    run()
