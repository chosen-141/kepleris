"""Cross-identification, periodic repeats and fit sensitivity of isolated features."""

from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq, least_squares

from acquire import PRE, ROOT
from field import calc
from scan import DT, GRID, distance, load, load_catalog, medstd
from windows import intervals


def selected():
    if Path("cohort.csv").exists():
        a = pd.concat(
            [pd.read_csv(ROOT / f"{k}.comp") for k in pd.read_csv("cohort.csv").kepid]
        )
    else:
        a = pd.concat([pd.read_csv(f) for f in ROOT.glob("*.comp")])
    return a[(a.z >= 8) & a.box & (a.clean == True) & (a.sign == 1)].sort_values("kic")


def identify(C):
    kp = pd.read_csv(PRE / "koi.csv", low_memory=False)
    tce = pd.read_csv(PRE / "tce.csv", low_memory=False)
    ps = pd.read_csv(PRE / "ps")
    toi = pd.read_csv(PRE / "toi")
    b = pd.read_csv(
        StringIO((PRE / "variables").read_text().split("#Table")[1].split("\n", 1)[1]),
        sep="\t",
        comment="#",
        dtype=str,
    ).iloc[2:]
    for col in ["Per", "BJD0", "_RA", "_DE"]:
        b[col] = pd.to_numeric(b[col], errors="coerce")
    b = b.rename(columns={"_RA": "ra", "_DE": "dec"})
    rows = []
    for le in C.itertuples():
        r = kp[kp.kepid == le.kic].iloc[0]
        for dataset, name, cID, p0, t0, offset in [
            (kp, "KOI", "kepoi_name", "koi_period", "koi_time0bk", 0),
            (tce, "TCE", "tce_plnt_num", "tce_period", "tce_time0bk", 0),
            (ps, "PS", "pl_name", "pl_orbper", "pl_tranmid", 2454833),
            (toi, "TOI", "toi", "pl_orbper", "", 0),
            (b, "EB", "KIC", "Per", "BJD0", 54833),
        ]:
            arc = 3600 * np.hypot(
                (dataset.ra - r.ra) * np.cos(np.deg2rad(r.dec)), dataset.dec - r.dec
            )
            for idx, u in dataset[arc < 100].iterrows():
                p = u[p0]
                t = u[t0] - offset if t0 else np.nan
                miss = ((le.t0 - t + 0.5 * p) % p - 0.5 * p) * 24
                i = u[cID] if name != "TCE" else f"{int(u.kepid)}.{u[cID]}"
                rows.append([le.kic, name, i, arc[idx], p, t, miss])
    df = pd.DataFrame(
        rows, columns="kic catalog id arcsec period epoch dt_hours".split()
    )
    df.to_csv("crossmatch.csv", index=False, float_format="%.11g")
    return df


def constraints(le, X, m, st, match):
    t = X[0, m]
    e = le.t0
    h = le.hours / 24
    gaps = []
    for mode, R in [("any", (h + DT) * 0.5), ("core", 0.25 * h)]:
        for l, r in intervals(t - e, R, 40.0, 1600.0):
            gaps.append([le.kic, mode, l, r])
    alt = match[(match.kic == le.kic) & (match.period > 40)]
    tests = list(zip(alt.id, alt.period))
    pairs = pd.read_csv(ROOT / f"{le.kic}.pair")
    for row in pairs.query("split>9000 and sign==1").itertuples():
        if (
            abs((e - row.epoch + 0.5 * row.period) % row.period - 0.5 * row.period)
            < 0.5 * h
        ):
            tests.append(("seed", row.period))
    results = []
    for label, P in tests:
        kt = np.arange(-40, 41)
        events = e + kt * P
        for n, t1 in zip(kt, events):
            if not GRID[0] < t1 < GRID[-1]:
                continue
            a = calc(X[:, m], le._replace(t0=t1), label)
            # use both flanks within the window
            z = (t - t1) / h
            if (
                a is None
                or min(((z < -0.7) & (z > -2.4)).sum(), ((z > 0.7) & (z < 2.4)).sum())
                < 0.35 * h / DT
            ):
                continue
            results.append([le.kic, label, P, n, t1, *a[2:6]])
    return gaps, results


def shape(x, h, ingress):

    def f(v):
        z = np.minimum(abs(v), 0.5)
        return np.sign(v) * (
            z - 0.5 * np.maximum(z - 0.5 + ingress, 0.0) ** 2 / ingress
        )

    u = 0.5 * DT / h
    return (f(x + u) - f(x - u)) / (2 * u)


def orbit(P, M, R, r, h):
    # T14 from an exact circular chord. k and observed depth are proxies.
    a = 215.03 / R * (P / 365.25) ** (2 / 3) * M ** (1 / 3)
    num = (1 + r) ** 2 - a * a * np.sin(np.pi * h / P) ** 2
    b = np.sqrt(max(0, num)) / (np.cos(np.pi * h / P))
    v = np.arcsin(np.sqrt(max(0, (1 - r) ** 2 - b * b) / (a * a - b * b)))
    return b, (h - v * P / np.pi) * 12


def profile(le, X, m, st, gaps):
    t, y, b = X[:3, m]
    e, h = le.t0, le.hours / 24
    P = min(g[2] for g in gaps if g[1] == "any")
    out = []
    for z in [1.5, 1.8, 2.4]:
        q = abs(t - e) < z * h
        x = (t[q] - e) / h
        F = (1 - y[q] / np.median(y[q])) * 1.0e6
        for order in [2, 3]:
            L = np.column_stack([x**i for i in range(order + 1)])
            Q = np.linalg.qr(L)[0]
            scale = medstd(np.diff(F)) / np.sqrt(2)

            def fit(u):
                e0, h0, depth, frac = u
                c = F - depth * shape((x * h - e0) / h0, h0, frac)
                return (c - Q @ (Q.T @ c)) / scale

            best = least_squares(
                fit,
                [0, h, le.loss, 0.095],
                bounds=(
                    [-0.25 * h, 0.60 * h, 0.1 * le.loss, 0.005],
                    [0.25 * h, 1.35 * h, 1.9 * le.loss, 0.35],
                ),
            )
            a, d, loss, frac = best.x
            r = np.sqrt(loss * 1.0e-6)
            R = st.rstar
            M = st.mstar
            p0 = brentq(
                lambda p: (
                    (215.03 / R * (p / 365.25) ** (2 / 3) * M ** (1 / 3))
                    * np.sin(np.pi * d / p)
                    - (1 + r)
                ),
                2,
                1.0e6,
            )
            impact, ingress = orbit(max(P, p0), M, R, r, d)
            fit2 = least_squares(
                lambda u: fit([*u, ingress / (24 * d)]),
                best.x[:3],
                bounds=(
                    [-0.25 * h, 0.60 * h, 0.1 * le.loss],
                    [0.25 * h, 1.35 * h, 1.9 * le.loss],
                ),
            )
            out.append(
                [
                    le.kic,
                    z,
                    order,
                    e + a,
                    24 * d,
                    loss,
                    r * 109.1 * R,
                    24 * d * frac,
                    p0,
                    P,
                    impact,
                    ingress,
                    2 * (fit2.cost - best.cost),
                    scale,
                ]
            )
    return out


def run():
    C = selected()
    matches = identify(C)
    g, tt = load_catalog()
    gaps = []
    profiles = []
    repeat = []
    S = pd.read_csv(ROOT / "priority.csv").set_index("kepid")
    for le in C.itertuples():
        k = le.kic
        X = load(k, True)
        m = distance(X[0], g[k], tt) > 1
        a, b = constraints(le, X, m, S.loc[k], matches)
        gaps += a
        repeat += b
        profiles += profile(le, X, m, S.loc[k], a)
    for file, row, col in [
        ("blind", gaps, "kic coverage start end"),
        (
            "profile",
            profiles,
            "kic span deg bk hours depth radius ingress_h P0 Pgap b_gap tau_gap chi2penalty sigma",
        ),
        ("repeats", repeat, "kic model period cycle bk pdc sap pdc_t sap_t"),
    ]:
        pd.DataFrame(row, columns=col.split()).to_csv(
            file + ".csv", index=False, float_format="%.10g"
        )


if __name__ == "__main__":
    run()
