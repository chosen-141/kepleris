"""Stress fixed nearby windows against quality cuts and neighboring light curves."""

from timing import *
from controltest import extract
from blind import step
import sys


def scan(ephem, kid, files, zz, tag):
    p, e, h = ephem
    out = []
    for f in files:
        source, q, channel, t, _, v = extract(f)
        assert source == kid
        if kid == 9146018:
            keep = allow(t)
            t = t[keep]
            v = v[keep]
        with fits.open(f) as hd:
            d = hd[1].data
            qt = d["TIME"].astype(float)
            flag = d["SAP_QUALITY"].astype(int)
            finite = np.isfinite(qt)
            aux = [
                d[key].astype(float)
                for key in (
                    "SAP_BKG",
                    "MOM_CENTR1",
                    "MOM_CENTR2",
                    "POS_CORR1",
                    "POS_CORR2",
                )
            ]
            idx = np.searchsorted(qt[finite], t)
            assert np.max(np.abs(qt[finite][idx] - t)) < 1e-5
            matrix = np.column_stack([v, *[x[finite][idx] for x in aux]])
            desat = qt[(flag & 32) > 0]
            zero = qt[(flag & 16) > 0]
            sigma = deltas(v[:, 0])
            for n in np.unique(np.rint((t - e) / p).astype(int)):
                center = e + n * p
                dt = t - center
                u = np.abs(dt) < 0.6
                # Same coverage conditions as the compiled grid.
                if (np.abs(dt) < h * 0.5).sum() < 1 or min(
                    np.sum(dt[u] > 0.16), np.sum(dt[u] < -0.16)
                ) < 2:
                    continue
                pulse0 = pulse(dt[u], h, step)
                a = np.column_stack([np.ones(u.sum()), dt[u], -pulse0])
                if np.linalg.matrix_rank(a) < 3:
                    continue
                w = np.linalg.pinv(a)[-1]
                val = w @ matrix[u]
                z = np.column_stack([dt[u] ** 3, dt[u] ** 2, a])
                curved = np.linalg.pinv(z)[-1] @ v[u]
                detail = dict(
                    label=tag,
                    kic=kid,
                    q=q,
                    n=n,
                    mid=center,
                    depth=val[0],
                    sap=val[1],
                    se=np.linalg.norm(w) * sigma,
                    curved=curved[0],
                    curved_sap=curved[1],
                    curved_se=np.linalg.norm(np.linalg.pinv(z)[-1]) * sigma,
                    background=val[2],
                    cx=val[3],
                    cy=val[4],
                    dx=val[5],
                    dy=val[6],
                    desat_hr=24 * np.nanmin(np.r_[np.abs(desat - center), 999]),
                    zero_hr=24 * np.nanmin(np.r_[np.abs(zero - center), 999]),
                    inside=(np.abs(dt) < h * 0.5).sum(),
                    gap=(np.abs(qt[flag != 0] - center) < h * 0.5).sum(),
                    h=h,
                )
                out.append(detail)
    return pd.DataFrame(out)


def summary(tag, subset, z):
    r = dict(label=tag, selection=subset, n=len(z))
    if len(z) < 2:
        return r
    for k in [
        "depth",
        "sap",
        "curved",
        "curved_sap",
        "background",
        "cx",
        "cy",
        "dx",
        "dy",
    ]:
        w = (z.curved_se if k.startswith("curved") else z.se).to_numpy() ** -2
        y = z[k].values
        ok = np.isfinite(y)
        if np.sum(ok) < 2:
            continue
        w = w[ok] / w[ok].sum()
        y = y[ok]
        r[k] = w @ y
        r[k + "_se"] = np.linalg.norm(w * (y - w @ y)) * np.sqrt(len(y) / (len(y) - 1))
    return r


def common(products, epoch):
    out = []
    target = epoch.mid
    for f in products[products.quarter == 15].itertuples():
        kid, q, ch, t, cad, v = extract(C / "nearby" / f.file)
        if ch != 46:
            continue
        dt = t - target
        u = np.abs(dt) < 0.6
        if np.sum(np.abs(dt) < 0.12) < 3 or u.sum() < 20:
            continue
        a = np.column_stack([np.ones(u.sum()), dt[u], -pulse(dt[u], epoch.h, step)])
        b = np.column_stack([dt[u] ** 3, dt[u] ** 2, a])
        w = np.linalg.pinv(a)[-1]
        d, s = w @ v[u]
        d2, s2 = np.linalg.pinv(b)[-1] @ v[u]
        out.append(
            dict(
                kic=kid,
                mid=target,
                depth=d,
                sap=s,
                curved=d2,
                curved_sap=s2,
                white_se=deltas(v[:, 0]) * np.linalg.norm(w),
            )
        )
    df = pd.DataFrame(out)
    df.to_csv(D / "event1419.csv", index=False, float_format="%.10g")
    print("Event 1419", len(df), df[df.kic != 9210020].median().round(1).to_dict())


def main():
    products = pd.concat(
        [pd.read_csv(p) for p in sorted((D / "inputs").glob("control*.csv"))]
    )
    candidates = pd.read_csv(D / "blind.csv").query(
        "sign==1 and ((width==12 and kic in [9210020,9209807,9146204]) or (width==10 and kic==9145984) or (width==5 and kic==9145817))"
    )
    tests = [(k, 9146018, clocks[k][:3]) for k in "ABC"]
    for r in candidates.itertuples():
        tests.append((str(r.kic), r.kic, (r.period, r.mid, step * r.width)))
    tables = []
    scores = []
    for tag, kid, ephem in tests:
        paths = (
            sorted(C.glob("*_llc.fits"))
            if kid == 9146018
            else [C / "nearby" / s for s in products[products.kic == kid].file]
        )
        z = scan(ephem, kid, paths, products, tag)
        if tag == "9210020":
            common(products, z.iloc[z.depth.argmax()])
        tables.append(z)
        for selection, v in [
            ("all", z),
            ("no_desat_12h", z[z.desat_hr > 12]),
            ("no_desat_24h", z[z.desat_hr > 24]),
            ("complete_core", z[(z.gap == 0) & (z.inside >= 0.9 * z.h / step)]),
            ("omit_largest", z.drop(z.depth.idxmax())),
            ("early", z[z.q <= 8]),
            ("late", z[z.q > 8]),
            ("odd", z[z.n % 2 != 0]),
            ("even", z[z.n % 2 == 0]),
        ]:
            scores.append(summary(tag, selection, v))
        for q in range(1, 5):
            scores.append(summary(tag, "season_" + str(q), z[z.q % 4 == q % 4]))
    pd.concat(tables).to_csv(
        D / "artifact_events.csv", index=False, float_format="%.10g"
    )
    pd.DataFrame(scores).to_csv(
        D / "artifact_scores.csv", index=False, float_format="%.9g"
    )


if __name__ == "__main__":
    main()
