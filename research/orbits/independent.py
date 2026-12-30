"""Independent local TESS test with linear projection and sector randomization."""

import numpy as np
import pandas as pd
from astropy.io import fits

from profile_fit import D, a, b, exp, modes, robust, trap


def block(f):
    with fits.open(f) as h:
        q = int(h[0].header["SECTOR"])
        v = h[1].data
        t = v.TIME.astype(float) + 2167
        y = v.PDCSAP_FLUX.astype(float)
        ok = np.isfinite(t + y) & (v.QUALITY == 0) & (abs(a.off(t)) > 0.19)
        t, y = t[ok], y[ok]
        y = 1e6 * (y / np.median(y) - 1)
        keep = abs(y) < 6 * robust(y)
        t, y = t[keep], y[keep]
    # No filtering or exclusion at the candidate phase in the data fit.
    # The strong 13.12 d transit is excluded globally.
    ang = 2 * np.pi * t[:, None] * modes[:12]
    H = np.column_stack([np.ones_like(y), np.sin(ang), np.cos(ang)])
    return q, t, y, H


def score(data, off, deg=1, width=0.55):
    q, t, y, H = data
    delta = exp["TESS"]
    p = b
    num = np.arange(
        np.floor((t[0] - p.t0 - off) / p.p),
        np.ceil((t[-1] - p.t0 - off) / p.p) + 1,
        dtype=int,
    )
    for n in num:
        tc = p.t0 + n * p.p + off
        i, j = np.searchsorted(t, [tc - width, tc + width])
        if j - i < 0.68 * 2 * width / delta:
            continue
        x = t[i:j] - tc
        if (
            min(sum(x < -0.65 * p.h), sum(x > 0.65 * p.h)) < 0.35 * width / delta
            or sum(abs(x) < 0.5 * p.h) < 0.78 * p.h / delta
        ):
            continue
        B = np.column_stack([H[i:j]] + [x**k for k in range(1, deg + 1)])
        z = -trap(x, p, delta)
        z0 = z - B @ np.linalg.solve(B.T @ B, B.T @ z)
        y0 = y[i:j]
        # Fixed prechosen noise scale for all sectors, nearly uniform in this target.
        g = z0 @ y0
        h = z0 @ z0
        yield [q, off, n, g, h, g / h, (g + 38.554 * (z0 @ z)) / h]


def p_sign(x):
    n = len(x)
    signs = 1 - 2 * ((np.arange(2**n)[:, None] >> np.arange(n)) % 2)
    return np.mean(signs @ x >= x.sum() - 1.0e-8)


def analyze():
    blocks = [block(f) for f in sorted(D.glob("tess*48031665-*_lc.fits"))]
    off = np.r_[0, np.linspace(0.84, b.p - 0.84, 243)]
    control = []
    summary = []
    for degree, width in [(1, 0.55), (2, 0.65)]:
        results = []
        for data in blocks:
            for d in off:
                results.extend(score(data, d, degree, width))
        df = pd.DataFrame(
            results, columns=["sector", "offset", "n", "g", "h", "depth", "inj"]
        )
        true = df.query("offset==0").copy()
        for s in [true, df.query("offset!=0")]:
            assert np.allclose(s.inj - s.depth, 38.554, rtol=1.0e-5)
        true.to_csv(f"local_{degree}.csv", index=False, float_format="%.10g")
        v = df.groupby(["sector", "offset"])[["g", "h"]].sum().unstack(fill_value=0)
        g, h = v.g.values, v.h.values
        depth = g.sum(axis=0) / h.sum(axis=0)
        n = len(g)
        omit = (g[:, 0].sum() - g[:, 0]) / (h[:, 0].sum() - h[:, 0])
        rng = np.random.default_rng(972)
        idx = rng.integers(1, len(off), size=(n, 100000))
        r = np.arange(n)[:, None]
        stat = g[r, idx].sum(axis=0) / np.sqrt(h[r, idx].sum(axis=0))
        real = g[:, 0].sum() / np.sqrt(h[:, 0].sum())
        pr = (1 + sum(stat >= real)) / (1 + len(stat))
        ps = p_sign(g[:, 0])
        unc = (
            np.linalg.norm(g[:, 0] - h[:, 0] * depth[0])
            / h[:, 0].sum()
            * np.sqrt(n / (n - 1))
        )
        summary.append(
            [
                degree,
                width,
                len(true),
                n,
                depth[0],
                unc,
                min(omit),
                max(omit),
                ps,
                pr,
                np.std(depth[1:], ddof=1),
                max(depth[1:]),
                np.mean(depth[1:] >= depth[0]),
            ]
        )
        for d, u in zip(off[1:], depth[1:]):
            control.append([degree, d, u])
    out = pd.DataFrame(
        summary,
        columns=[
            "degree",
            "width",
            "events",
            "sectors",
            "depth",
            "sector_se",
            "omit_min",
            "omit_max",
            "sector_sign_p",
            "phase_mix_p",
            "sham_sd",
            "sham_max",
            "sham_frac",
        ],
    )
    out.to_csv("independent.csv", index=False, float_format="%.9g")
    pd.DataFrame(control, columns=["degree", "offset", "depth"]).to_csv(
        "local_shams.csv", index=False, float_format="%.8g"
    )
    print(out.to_string())


if __name__ == "__main__":
    analyze()
