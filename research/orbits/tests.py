"""Secondary eclipse, independent ephemeris, controls and pulsation leakage."""

from dataclasses import replace

import numpy as np
import pandas as pd
from astropy.io import fits

from independent import p_sign
from profile_fit import (
    D,
    K,
    O,
    b,
    detrend,
    events,
    exp,
    model,
    series,
    trap,
)


def stats(E, p, tag):
    g, h = np.asarray([model(e, p, tag) for e in E]).T
    n, q = np.array([(e[0], e[2]) for e in E]).T
    sectors, x = np.unique(q, return_inverse=True)
    k = len(sectors)
    G = np.bincount(x, g)
    H = np.bincount(x, h)
    depth = g.sum() / h.sum()
    se = np.linalg.norm(G - H * depth) / h.sum() * np.sqrt(k / (k - 1))
    omit = (g.sum() - G) / (h.sum() - H)
    return [len(n), k, depth, se, min(omit), max(omit), p_sign(G)]


def load_blind(tag, inject=0):
    obs = []
    prod = pd.read_csv("products.csv")
    for file in prod[(prod.kic == K) & (prod.cadence == tag)].file:
        path = (D if tag != "LC" else O) / file
        with fits.open(path) as h:
            u = h[0].header
            q = u["SECTOR"] if tag == "TESS" else u["QUARTER"]
            v = h[1].data
            t = v.TIME.astype(float) + (2167 if tag == "TESS" else 0)
            y = v.PDCSAP_FLUX.astype(float)
            ok = np.isfinite(t + y) & (
                v["QUALITY" if tag == "TESS" else "SAP_QUALITY"] == 0
            )
            t, y = t[ok], y[ok]
            y = 1e6 * (y / np.median(y) - 1)
            y -= inject * trap(b.off(t), b, exp[tag])
            r, s = detrend(t, y, None, K, blind=True)
            keep = abs(r) < max(6 * s, 1000)
            obs.append(
                np.column_stack(
                    [
                        t[keep],
                        r[keep],
                        np.full(keep.sum(), s),
                        np.full(keep.sum(), q),
                        y[keep],
                    ]
                )
            )
    A = np.vstack(obs)
    return A[A[:, 0].argsort()].T


def variants():
    results = []
    plans = []
    rng = np.random.default_rng(972)
    for tag in exp:
        blind = load_blind(tag)
        inj = load_blind(tag, 38.554)[:4]
        for name, data in [
            ("main", series(b, tag)),
            ("sap", series(b, tag, "sap")),
            ("blind", blind[:4]),
            ("injected", inj),
        ]:
            E = list(events(data, b, tag))
            results.append([name, tag, "target", *stats(E, b, tag)])
            if name == "injected":
                continue
            for key, sample in [
                ("odd", [e for e in E if e[0] % 2]),
                ("even", [e for e in E if e[0] % 2 == 0]),
                ("half", list(events(data, b, tag, b.p / 2))),
                ("first", E[: len(E) // 2]),
                ("last", E[len(E) // 2 :]),
            ]:
                if len({e[2] for e in sample}) > 1:
                    results.append([name, tag, key, *stats(sample, b, tag)])
            # Catalog ephemeris and duration imposed. Exclude only the primary, via identity check in events.
            dr25 = replace(b, p=7.82187328, t0=123.49907, h=3.8417 / 24, ingress=0.025)
            dr25E = list(events(data, dr25, tag, accept=True))
            results.append([name, tag, "dr25", *stats(dr25E, dr25, tag)])
            if tag == "TESS":
                mapped = np.unique(data[3])
                choices = []
                for d in np.r_[0, np.linspace(0.84, b.p - 0.84, 137)]:
                    ee = E if d == 0 else list(events(data, b, tag, d))
                    GH = np.zeros((len(mapped), 2))
                    for ev in ee:
                        GH[np.searchsorted(mapped, ev[2])] += model(ev, b, tag)
                    choices.append(GH)
                g, h = np.array(choices).T
                idx = rng.integers(1, len(choices), size=(len(mapped), 100000))
                r = np.arange(len(mapped))[:, None]
                sim = g[r, idx].sum(axis=0) / np.sqrt(h[r, idx].sum(axis=0))
                actual = g[:, 0].sum() / np.sqrt(h[:, 0].sum())
                frac = (1 + sum(sim >= actual)) / (len(sim) + 1)
                plans.append(
                    [name, actual, len(sim), frac, np.median(sim), np.std(sim)]
                )
    pd.DataFrame(
        results,
        columns=[
            "method",
            "cadence",
            "test",
            "n",
            "groups",
            "depth",
            "group_se",
            "omit_low",
            "omit_high",
            "p_sign",
        ],
    ).to_csv("vetoes.csv", index=False, float_format="%.9g")
    pd.DataFrame(
        plans, columns=["method", "observed", "draws", "mixed_p", "median", "std"]
    ).to_csv("phase_mix.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    variants()
