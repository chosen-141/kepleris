"""Control the strongest isolated features using other stars on matching spacecraft cadences."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from acquire import ROOT, search
from morphology import trapezoid
from scan import DT, distance, load, load_catalog, medstd, products


def template(le, t):
    h = le.hours / 24
    return trapezoid((t - le.t0) / h, h / DT)


def calc(data, le, key):
    t, y, b, q, cx, cy, bkg, dx, dy, cad = data
    s = (t - le.t0) / (le.hours / 24)
    idx = abs(s) < 2.4
    if (
        idx.sum() < 1.65 * le.hours / 24 / DT
        or (np.abs(s) < 0.5).sum() < 0.5 * le.hours / 24 / DT
        or min((s < -0.7).sum(), (s > 0.7).sum()) < 0.35 * le.hours / 24 / DT
    ):
        return None
    v = template(le, t[idx])
    x = s[idx]
    mat = np.column_stack([np.ones(len(x)), x, x * x, v])
    f = (1 - data[1:3, idx] / np.median(data[1:3, idx], axis=1)[:, None]).T * 1e6
    Y = np.column_stack([f, data[4:9, idx].T])
    a = np.linalg.pinv(mat)
    vals = a @ Y
    err = np.sqrt(
        np.sum((Y - mat @ vals) ** 2, axis=0) / (len(x) - 4) * (a[-1] ** 2).sum()
    )
    return [le.kic, key, vals[-1, 0], vals[-1, 1], *(vals[-1] / (err + 1e-20))]


def one(g, tt, le, ks):
    ke = le.kic
    X = load(ke, True)
    mask = distance(X[0], g[ke], tt) > 1
    m = (abs(X[0] - le.t0) < 9) & (X[3] == le.q) & mask
    D = X[:, m]
    t = D[0]
    fields = []
    calcs = []
    tag = next(
        f.split("-")[1].split(",")[0]
        for f in products(ke)
        if int(fits.getval(search(f.split(",")[0]), "QUARTER")) == le.q
    )
    for k in ks:
        name = f"kplr{k:09d}-{tag}"
        if not search(name).is_file():
            continue
        with fits.open(search(name), memmap=False) as h:
            raw = h[1].data
            hdr = h[0].header
            cols = "TIME PDCSAP_FLUX SAP_FLUX SAP_QUALITY MOM_CENTR1 MOM_CENTR2 SAP_BKG POS_CORR1 POS_CORR2 CADENCENO".split()
            z = np.array([raw[c].astype(float) for c in cols])
            z = z[
                :,
                (z[3] == 0)
                & np.isfinite(z[:3].sum(axis=0))
                & (abs(z[0] - le.t0) < 9.2),
            ]
            if not z.shape[1]:
                continue
            z = z[:, distance(z[0], g[k], tt) > 1]
            # Match cadence numbers. All stars sample a given spacecraft epoch simultaneously.
            _, i, j = np.intersect1d(D[9], z[9], return_indices=True)
            if len(i) < 0.7 * len(t):
                continue
            B = z[:, j].copy()
            B[0] = t[i]
            a = calc(B, le, k)
            if a:
                calcs.append(a + [int(hdr["MODULE"]), int(hdr["CHANNEL"])])
            if k == ke:
                continue
            for w in [1, 2]:
                u = B[w]
                y = (u - np.median(u)) / (medstd(u) + 1e-9)
                f = np.zeros(len(t))
                f[i] = y.clip(-5, 5)
                fields.append(f)
    M = np.array(fields)
    pc = np.linalg.eigh(M @ M.T)[1][:, -8:][:, ::-1].T @ M
    x = (t - le.t0) / (le.hours / 24)
    v = template(le, t)
    art = D[6:9].copy()
    art -= np.nanmedian(art, axis=1)[:, None]
    art /= np.nanstd(art, axis=1)[:, None]
    art = np.nan_to_num(art)
    f = (1 - D[1:3] / np.median(D[1:3], axis=1)[:, None]).T * 1e6
    out = []
    for size in [1.8, 2.4, 4.0, 7.0]:
        idx = abs(x) < size
        for model, cols in [
            ("linear", [x * 0 + 1, x]),
            ("quad", [x * 0 + 1, x, x * x]),
            ("cubic", [x * 0 + 1, x, x * x, x**3]),
            ("pointing", [x * 0 + 1, x, x * x, *art]),
            ("pc3", [x * 0 + 1, x, x * x, *pc[:3]]),
            ("pc8", [x * 0 + 1, x, x * x, *pc]),
            ("all", [x * 0 + 1, x, x * x, *art, *pc]),
        ]:
            mat = np.column_stack([*cols, v])[idx]
            y = f[idx]
            a = np.linalg.pinv(mat)
            dep = a @ y
            res = y - mat @ dep
            # Residual block sandwich at fixed selected time, six-cadence groups.
            infl = a[-1, :, None] * res
            block = (D[9, idx] // 6).astype(int)
            err = np.sqrt(
                np.sum(
                    np.stack([infl[block == i].sum(axis=0) for i in np.unique(block)])
                    ** 2,
                    axis=0,
                )
            )
            out.append(
                [
                    ke,
                    model,
                    size,
                    len(mat),
                    dep[-1, 0],
                    dep[-1, 1],
                    *err,
                    np.linalg.norm(a[-1]),
                ]
            )
    # Preserve a review extract. Centered per nine-day neighborhood.
    rows = []
    for j in np.where(abs(x) < 4.5)[0]:
        rows.append([ke, int(D[9, j]), t[j], *f[j], v[j], *D[4:9, j]])
    return calcs, out, rows


def run():
    g, tt = load_catalog()
    ks = sorted(int(f.stem) for f in ROOT.glob("*.count"))
    if Path("cohort.csv").exists():
        ks = sorted(pd.read_csv("cohort.csv").kepid)
    A = pd.concat(
        [pd.read_csv(ROOT / f"{k}.comp") for k in ks if (ROOT / f"{k}.comp").exists()]
    )
    C = A[(A.z >= 8) & (A.clean == True) & A.box & (A.sign == 1)]
    controls = []
    checks = []
    points = []
    for le in C.itertuples():
        a, b, c = one(g, tt, le, ks)
        controls += a
        checks += b
        points += c
        print(le.kic, len(a), flush=True)
    for f, row, col in [
        ("field", controls, "kic other pdc sap pdc_t sap_t cx cy bkg dx dy mod chan"),
        ("baselines", checks, "kic model width n pdc sap pdc_se sap_se norm"),
        ("series", points, "kic cadence bk pdc sap template cx cy bkg dx dy"),
    ]:
        pd.DataFrame(row, columns=col.split()).to_csv(
            f + ".csv", index=False, float_format="%.10g"
        )


if __name__ == "__main__":
    run()
