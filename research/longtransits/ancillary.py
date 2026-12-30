"""Flag sensitivity, centroid shifts and repeated-phase tests of the Kepler-100 event."""

import numpy as np
import pandas as pd
from astropy.io import fits

from acquire import PRE, search
from revisit import shape
from scan import DT, GRID, WIDTHS, compute, distance, lib, load, load_catalog


def fit(f, t, Q, X0):
    a = np.linalg.pinv(X0)
    b = a @ f
    inf = a[-1, :, None] * (f - X0 @ b)
    res = np.array([inf[Q == q].sum(axis=0) for q in np.unique(Q)])
    err = np.sqrt((res * res).sum(axis=0))
    return b[-1], err


def flagged(k, epoch, hours, name, kw, tt):
    with fits.open(search(name), memmap=False) as a:
        d = a[1].data
        header = a[0].header
        ext = a[1].header
        t, p, s, cx, cy, px, py, b, z, cad = np.array(
            [
                d[n].astype(float)
                for n in "TIME PDCSAP_FLUX SAP_FLUX MOM_CENTR1 MOM_CENTR2 POS_CORR1 POS_CORR2 SAP_BKG SAP_QUALITY CADENCENO".split()
            ]
        )
    q = distance(t, kw, tt) > 1
    h = hours / 24
    x = (t - epoch) / h
    idx = abs(x) < 2.4
    center = abs(x) < 0.5
    points = []
    cases = []
    X = np.column_stack(
        [
            (1 - p / np.nanmedian(p[idx])) * 1.0e6,
            (1 - s / np.nanmedian(s[idx])) * 1.0e6,
            cx,
            cy,
            px,
            py,
            b,
            (cx - px) * 1.0e3,
            (cy - py) * 1.0e3,
        ]
    )
    for i in np.where(idx)[0]:
        points.append([k, int(cad[i]), t[i], int(z[i]), int(q[i]), *X[i]])
    masks = [
        ("zero", z == 0),
        ("collateral", (z == 0) | (z == 8192)),
        ("all", np.ones(len(t), bool)),
        ("isolate", np.convolve((z != 0).astype(int), np.ones(3), mode="same") == 0),
    ]
    for level, m in masks:
        for width in [1.5, 1.8, 2.4]:
            r = (abs(x) < width) & m & q & np.isfinite(X).all(axis=1)
            for deg in [1, 2, 3]:
                Y = X[r]
                template = shape(x[r], h, 0.035)
                mat = np.column_stack([*[x[r] ** i for i in range(deg + 1)], template])
                if len(Y) < 10 or np.sum(template) < 3:
                    continue
                v, err = fit(Y, t[r], cad[r].astype(int) // 6, mat)
                cases.append(
                    [k, level, width, deg, len(Y), int(center[r].sum()), *v, *err]
                )
    events = []
    for flag in np.unique(z[center]):
        events.append(
            [
                k,
                int(header["QUARTER"]),
                int(header["MODULE"]),
                int(header["CHANNEL"]),
                ext["CROWDSAP"],
                int(flag),
                int(((z == flag) & center).sum()),
                int((z == flag).sum()),
                len(z),
            ]
        )
    return points, cases, events


def rvclock(k, kw, tt):
    ps = pd.read_csv(PRE / "ps")
    P = ps.query('pl_name=="Kepler-100 e"').iloc[0].pl_orbper
    X = load(k)
    m = distance(X[0], kw, tt) > 1
    # Deliberately exclude all measurements within two days of the selected feature.
    m &= abs(X[0] - 389.3235) > 2.0
    A = compute(X, m, lib())
    out = []
    for p in np.r_[P, P + np.arange(-100, 101) * 0.01]:
        for iw, wid in enumerate(WIDTHS):
            d, s, w, z, q = A[iw]
            ev = np.arange(GRID[0], GRID[0] + p, DT)
            locations = ev[None, :] + p * np.arange(26)[:, None]
            ix = np.rint((locations - GRID[0]) / DT).astype(int)
            valid = ix < len(GRID)
            ix = ix.clip(0, len(GRID) - 1)
            count = np.sum((w[ix] > 0) & valid, axis=0)
            ws = w[ix] ** 2 * valid
            cov = ws.sum(axis=0)
            score = (d[ix] * ws).sum(axis=0) / np.maximum(1.0e-9, np.sqrt(cov))
            SAP = (s[ix] * ws).sum(axis=0) / np.maximum(1.0e-9, cov)
            for sign in [1, -1]:
                val = sign * score
                val[count < 7] = -1.0e5
                j = val.argmax()
                if val[j] < 0:
                    continue
                out.append(
                    [
                        p,
                        wid,
                        sign,
                        int((count >= 7).sum()),
                        ev[j],
                        int(count[j]),
                        val[j],
                        sign * val[j] / np.sqrt(cov[j]),
                        SAP[j],
                    ]
                )
    frame = pd.DataFrame(
        out, columns="period width sign epochs epoch n z pdc sap".split()
    ).drop_duplicates()
    frame = frame.sort_values("z", ascending=False)
    frame = frame[(frame.period == P) | (~frame.duplicated(["period", "sign"]))]
    frame.to_csv("rvclock.csv", index=False, float_format="%.10g")


def main():
    g, tt = load_catalog()
    points = []
    cases = []
    events = []
    for k, e, h, f in [
        (6521045, 389.3235, 14.712228, "kplr006521045-2010078095331_llc.fits"),
        (8874090, 171.45656, 16.77194, "kplr008874090-2009259160929_llc.fits"),
    ]:
        a, b, c = flagged(k, e, h, f, g[k], tt)
        points += a
        cases += b
        events += c
    labels = "pdc sap cx cy dx dy bkg mx my".split()
    for f, rows, col in [
        ("cadences", points, "kic cadence bk flag outside".split() + labels),
        (
            "ancillary",
            cases,
            "kic policy width deg n central".split()
            + labels
            + ["se_" + i for i in labels],
        ),
        (
            "flags",
            events,
            "kic q module channel crowd flag central quarter total".split(),
        ),
    ]:
        pd.DataFrame(rows, columns=col).to_csv(
            f + ".csv", index=False, float_format="%.10g"
        )
    rvclock(6521045, g[6521045], tt)


if __name__ == "__main__":
    main()
