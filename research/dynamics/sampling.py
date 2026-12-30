"""Compare observed long-cadence phase with artificial sampling frequencies."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from clock_basis import coords
from free_search import metadata, readtimings
from obtain import D


def project(n, y, e, angle, train):
    # Independent line in each interval. Only the amplitude and phase fitted
    # in the training split are allowed to predict the late interval.
    r = {}
    for key, use in [("early", train), ("late", ~train)]:
        x = n[use]
        err = e[use]
        z = y[use]
        inv = 1 / np.maximum(0.5 * np.median(err), err)
        lim = 5 * max(np.median(err), 1.4826 * np.median(abs(z - np.median(z))))
        z = np.clip(z - np.median(z), -lim, lim)
        X = np.column_stack([np.ones_like(x), x - x.mean()]) * inv[:, None]
        Q = np.linalg.qr(X)[0]
        W = z * inv
        W -= Q @ (Q.T @ W)
        S = np.sin(angle[use]) * inv[:, None]
        C = np.cos(angle[use]) * inv[:, None]
        S -= Q @ (Q.T @ S)
        C -= Q @ (Q.T @ C)
        ss = np.sum(S * S, axis=0)
        cc = np.sum(C * C, axis=0)
        sc = np.sum(S * C, axis=0)
        sw = W @ S
        cw = W @ C
        det = ss * cc - sc**2
        valid = det >= 1.0e-7 * (inv @ inv) ** 2
        A = np.divide(cc * sw - sc * cw, det, out=np.zeros_like(det), where=valid)
        B = np.divide(ss * cw - sc * sw, det, out=np.zeros_like(det), where=valid)
        if key == "early":
            a, b = A, B
        m = S * a + C * b
        J = np.maximum(np.sum(m * m, axis=0), 1.0e-20)
        beta = (W @ m) / J
        resid = W[:, None] - m * beta
        se = np.sqrt(
            np.maximum(
                1.0,
                np.maximum(
                    np.sum(resid**2, axis=0),
                    len(x) * np.sum((m * resid) ** 2, axis=0) / J,
                )
                / (len(x) - 4),
            )
        )
        r[key + "_z"] = beta * np.sqrt(J) / se
        r[key + "_amp"] = np.hypot(A, B)
        if key == "late":
            r["gain"] = 1 - np.sum((W[:, None] - m) ** 2, axis=0) / (W @ W + 1.0e-12)
            r["phase_cos"] = (A * a + B * b) / (
                np.hypot(a, b) * np.hypot(A, B) + 1.0e-15
            )
            r["leverage"] = np.max(m * m, axis=0) / J
    r["success"] = (
        (r["early_z"] >= 4)
        & (r["late_z"] >= 3)
        & (r["gain"] > 0)
        & (r["phase_cos"] >= 0.8)
        & (r["leverage"] < 0.25)
    )
    return r


def samples_all(tag, meta, B, dt, delta):
    _, tms = readtimings(tag)
    grid = pd.read_csv(D / f"free_{tag}.csv").set_index("koi")
    first = B[:, 0].copy()
    for label, g in tms.groupby("KOI"):
        if label not in grid.index:
            continue
        h = meta.loc[label]
        f = grid.loc[label]
        t, n, y, e = g[["t", "N", "y", "e"]].to_numpy().T
        sky = coords(h.ra, h.dec)
        ok = (e <= 10 * np.median(e)) & (t > 131.52) & (t < 1590.99)
        n, t, y, e = [x[ok] for x in (n, t, y, e)]
        train = t < 1080
        if train.sum() < 24 or (~train).sum() < 12:
            continue
        # Inverting the correction from BJD is a contraction of order v/c.
        s = t.copy()
        for i in range(2):
            s = t - sum(
                np.interp(s, B[:, 1], B[:, l + 2]) * v for l, v in enumerate(sky)
            )
        phase = np.interp(s, B[:, 1], first)
        angle = np.column_stack(
            (phase, t / dt, phase[:, None] + np.outer(t - 860, delta))
        )
        fit = project(n, y, e, 2 * np.pi * (angle % 1), train)
        free = bool(
            f.early_z >= 4
            and f.late_z >= 3
            and f.phase_cos >= 0.8
            and f.gain > 0
            and f.leverage < 0.25
        )
        out = {
            "kic": h.kepid,
            "koi": label,
            "planet": h.kepler_name,
            "period": h.p,
            "ttv": f.ttv_period,
            "tag": f.tag,
            "free": free,
            "n": len(t),
            "depth": h.koi_depth,
            "median_err": np.median(e),
        }
        out.update({k: v[0] for k, v in fit.items()})
        out.update({"uniform_" + k: v[1] for k, v in fit.items()})
        yield out, fit


def run():
    B = np.load(D / "clock.npy")
    dt = json.loads(Path("clock.json").read_text())["cadence_minutes"] / 1440.0
    delta = np.r_[-np.arange(1, 51), np.arange(1, 51)] * 0.00987
    meta = metadata().set_index("KOI")
    report = []
    allout = []
    for tag in ["hol", "rowe"]:
        items = list(samples_all(tag, meta, B, dt, delta))
        df = pd.DataFrame([a for a, f in items])
        df.to_csv(D / f"samp_{tag}.csv", index=False, float_format="%.9g")
        df["timings"] = tag
        sel = df[df.success | df.free | df.uniform_success]
        allout.append(sel)
        print(
            tag,
            len(df),
            df.n.sum(),
            df.success.sum(),
            df.uniform_success.sum(),
            flush=True,
        )
        print(
            df[df.success][
                [
                    "koi",
                    "planet",
                    "n",
                    "depth",
                    "early_z",
                    "late_z",
                    "phase_cos",
                    "gain",
                    "uniform_gain",
                    "free",
                ]
            ]
            .round(3)
            .to_string(index=False),
            flush=True,
        )
        flags = np.vstack([r["success"] for a, r in items])
        totals = np.sum(flags, axis=0)
        for l, x in enumerate(totals):
            row = {
                "timings": tag,
                "method": ["observed", "uniform"][l] if l < 2 else "shifted",
                "delta": 0 if l < 2 else delta[l - 2],
                "tested": len(flags),
                "hosts": df.kic.nunique(),
                "events": df.n.sum(),
                "success": x,
                "untagged": np.sum(flags[~df.tag, l]),
                "both": np.sum(flags[df.free, l]),
            }
            report.append(row)
    pd.DataFrame(report).to_csv("sampling_counts.csv", index=False)
    pd.concat(allout).to_csv("sampling_cases.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    run()
