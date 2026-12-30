"""Stress test on two abrupt, opposite edges, tolerant of collateral cosmic-ray flags."""

import numpy as np
import pandas as pd
from astropy.io import fits

from acquire import ROOT, search
from scan import distance, load_catalog, medstd, products


def scanfile(k, f, kois, tt):
    with fits.open(search(f), memmap=False) as h:
        d = h[1].data
        q = int(h[0].header["QUARTER"])
        t, p, s, c, z = np.array(
            [
                d[name].astype(float)
                for name in [
                    "TIME",
                    "PDCSAP_FLUX",
                    "SAP_FLUX",
                    "CADENCENO",
                    "SAP_QUALITY",
                ]
            ]
        )
    m = np.isfinite(t + p + s) & ((z == 0) | (z == 8192))
    if m.sum() < 130:
        return [], 0
    m &= distance(t, kois, tt) > 1
    y = np.column_stack([p, s])
    y = (y / np.median(y[m], axis=0) - 1) * 1e6
    # Four adjacent samples on each side. A step time is the midpoint between them.
    I = np.arange(4, len(t) - 3)
    valid = np.convolve(m.astype(int), np.ones(8, dtype=int), mode="valid") == 8
    valid &= (c[I + 3] - c[I - 4]) == 7
    F = np.vstack([np.zeros(2), np.cumsum(np.nan_to_num(y), axis=0)])
    loss = (2 * F[I] - F[I - 4] - F[I + 4]) / 4
    if valid.sum() < 50:
        return [], 0
    sig = np.array([medstd(u) for u in loss[valid].T])
    st = (loss - np.median(loss[valid], axis=0)) / sig
    st[~valid] = 0.0
    tm = (t[I] + t[I - 1]) * 0.5
    # Opposite-sign edges separated by 8 to 44 exposures.
    counts = np.r_[0, np.cumsum(valid)]
    ok = valid & (np.arange(len(I)) + 8 < len(I))
    n = int(
        (
            counts[(np.where(ok)[0] + 45).clip(0, len(I))] - counts[np.where(ok)[0] + 8]
        ).sum()
    )
    rows = []
    for sign in [1, -1]:
        a = np.min(st * sign, axis=1)
        b = np.min(-st * sign, axis=1)
        i = np.where(a >= 2.45)[0]
        if not len(i):
            continue
        j = i[:, None] + np.arange(8, 45)[None, :]
        r, e = np.where((j < len(I)) & (b[j.clip(0, len(I) - 1)] >= 2.45))
        for aa, bb in zip(i[r], j[r, e]):
            if c[I[bb]] - c[I[aa]] != bb - aa:
                continue
            rows.append(
                [
                    k,
                    q,
                    sign,
                    0.5 * (tm[aa] + tm[bb]),
                    bb - aa,
                    min(a[aa], b[bb]),
                    a[aa],
                    b[bb],
                    loss[aa, 0] * sign,
                    -loss[bb, 0] * sign,
                    loss[aa, 1] * sign,
                    -loss[bb, 1] * sign,
                ]
            )
    return rows, n


def run():
    g, tt = load_catalog()
    for k in pd.read_csv(ROOT / "priority.csv").kepid:
        out = ROOT / f"{k}.jump"
        if not (ROOT / f"{k}.count").exists() or out.is_file():
            continue
        rows = []
        nt = 0
        for f in products(k):
            a, n = scanfile(k, f.split(",")[0], g[k], tt)
            rows += a
            nt += n
        d = pd.DataFrame(
            rows,
            columns="kic q sign bk width score start end pdc1 pdc2 sap1 sap2".split(),
        )
        (ROOT / f"{k}.nedge").write_text(str(nt))
        d["trials"] = nt
        d.to_csv(out, index=False, float_format="%.10g")
        print(k, len(d), nt, d.score.max(), flush=True)


if __name__ == "__main__":
    run()
