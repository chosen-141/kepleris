"""Symmetric single and pair-seeded transit search on a regular barycentric grid."""

import ctypes as ct
import subprocess
import sys
import time

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.signal import find_peaks

from acquire import HERE, PRE, ROOT, search

DT = 0.02043365
WIDTHS = np.array([8, 13, 20, 30, 44])
CUT = 1090.0
GRID = 130.0 + DT * np.arange(int((1592.0 - 130.0) / DT))
NKEEP = 10
COLS = "score epoch period fit_n fit_pos fit_z fit_drop fit_peak fit_depth fit_sap test_n test_pos test_z test_drop test_peak test_depth test_sap".split()
F = ct.c_double
I = ct.c_int
D = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")


def lib():
    so = ROOT / "ev.so"
    if not so.exists() or so.stat().st_mtime < (HERE / "events.cpp").stat().st_mtime:
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-fPIC",
                "-shared",
                "-o",
                str(so),
                str(HERE / "events.cpp"),
            ],
            check=True,
        )
    v = ct.CDLL(str(so))
    v.local.argtypes = [I, D, D, D, F, F, I, D, D]
    v.local.restype = None
    v.pairs.argtypes = [
        I,
        D,
        D,
        D,
        D,
        I,
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
        I,
        F,
        F,
        I,
        D,
    ]
    v.pairs.restype = ct.c_int64
    return v


def load_catalog():
    k = pd.read_csv(PRE / "koi.csv", low_memory=False)
    d = pd.read_csv(
        PRE / "times",
        sep="\t",
        comment="#",
        usecols=["KOI", "tn", "O-C", "Over", "Out", "f_O-C", "e_O-C"],
        dtype=str,
    ).iloc[2:]
    for c in ["KOI", "tn", "O-C", "Over", "Out", "e_O-C"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[(d.Out == 0) & (d.Over == 0) & (d["f_O-C"] != "*") & (d["e_O-C"] > 0)]
    d["bk"] = d.tn + 67 + d["O-C"] / 1440
    return {i: q for i, q in k.groupby("kepid")}, {
        i: np.sort(a.bk.values) for i, a in d.groupby("KOI")
    }


def products(k):
    r = ROOT / f"{k}.receipt"
    if r.exists():
        return r.read_text().strip().splitlines()
    tab = pd.concat(pd.read_csv(a) for a in sorted(HERE.glob("files_*.csv")))
    return [f"{p.file},{p.sha256}" for p in tab[tab.kic == k].itertuples()]


def load(k, more=False):
    data = []
    for s in products(k):
        f, h = s.split(",")
        with fits.open(search(f), memmap=False) as a:
            d = a[1].data
            assert int(a[0].header["KEPLERID"]) == k
            q = int(a[0].header["QUARTER"])
            t = d["TIME"].astype(float)
            y = d["PDCSAP_FLUX"].astype(float)
            b = d["SAP_FLUX"].astype(float)
            mask = (d["SAP_QUALITY"] == 0) & np.isfinite(t + y + b)
            if not mask.any():
                continue
            row = [t[mask], y[mask], b[mask], t[mask] * 0 + q]
            if more:
                row.extend(
                    d[col][mask].astype(float)
                    for col in [
                        "MOM_CENTR1",
                        "MOM_CENTR2",
                        "SAP_BKG",
                        "POS_CORR1",
                        "POS_CORR2",
                        "CADENCENO",
                    ]
                )
            data.append(np.stack(row))
    x = np.hstack(data)
    assert (np.diff(x[0]) > 0).all()
    return x


def distance(t, kois, timing, skip=""):
    d = np.ones(len(t)) * 1e8
    for r in kois.itertuples():
        if r.kepoi_name == skip:
            continue
        p, e, h = r.koi_period, r.koi_time0bk, r.koi_duration / 24
        if not np.isfinite(p + e + h):
            continue
        limit = max(0.050, h * 0.94)
        d = np.minimum(d, np.abs((t - e + p / 2) % p - p / 2) / limit)
        u = timing.get(float(r.kepoi_name[1:]), [])
        if len(u):
            j = np.searchsorted(u, t)
            for i in [j, j - 1]:
                d = np.minimum(d, abs(t - u[i.clip(0, len(u) - 1)]) / limit)
    return d


def medstd(y):
    return np.median(np.abs(y - np.median(y))) * 1.4826022


def compute(X, m, library, widths=WIDTHS, inject=None):
    # output depth and SAP analogue in ppm, inverse error and raw score
    A = np.zeros((len(widths), 5, len(GRID)))
    for q in np.unique(X[3]).astype(int):
        idx = (X[3] == q) & m
        if idx.sum() < 130:
            continue
        t, y, b = X[:3, idx]
        r = (y / np.median(y) - 1) * 1e6
        s = (b / np.median(b) - 1) * 1e6
        stop = np.searchsorted(t, CUT)
        if inject is not None:
            r -= inject[idx]
            s -= inject[idx]
        for sl in [slice(0, stop), slice(stop, len(t))]:
            u = t[sl].copy()
            v = r[sl].copy()
            w = s[sl].copy()
            if len(u) < 130:
                continue
            keep = np.diff(u) < 1.3 * DT
            sigma = medstd(np.diff(v)[keep]) / np.sqrt(2)
            if not np.isfinite(sigma) or sigma <= 0:
                continue
            j = slice(*np.searchsorted(GRID, [u.min(), u.max()]))
            centres = GRID[j]
            for iw, width in enumerate(widths):
                z = np.zeros((len(centres), 3))
                library.local(len(u), u, v, w, DT, width * DT, len(centres), centres, z)
                # Repeatable long trends inflate the effective noise at that duration.
                sn = z[:, 0] * z[:, 2] / sigma
                valid = z[:, 2] > 0
                if valid.sum() < 70:
                    continue
                inflation = max(1.0, medstd(sn[valid]))
                A[iw, 0, j] = z[:, 0]
                A[iw, 1, j] = z[:, 1]
                A[iw, 2, j] = z[:, 2] / (sigma * inflation)
                A[iw, 3, j] = sn / inflation
                A[iw, 4, j] = q
    return A


def evaluate(A, library, k):
    event = []
    sparse = []
    stats = []
    for iw, width in enumerate(WIDTHS):
        y, s, w, z, q = A[iw]
        valid = w > 0
        for sign in [1, -1]:
            peaks = find_peaks(sign * z, height=2.9, distance=max(width, 16))[0].astype(
                "i"
            )
            for i in peaks:
                event.append(
                    (
                        k,
                        sign,
                        width,
                        i,
                        int(q[i]),
                        GRID[i],
                        sign * z[i],
                        sign * y[i],
                        sign * s[i],
                        1 / w[i],
                    )
                )
            for cut in [CUT, 9999.0]:
                r = np.zeros((NKEEP, len(COLS)))
                n = library.pairs(
                    len(z), GRID, z, s, w, len(peaks), peaks, sign, DT, cut, NKEEP, r
                )
                stats.append([k, sign, width, cut, valid.sum(), len(peaks), n])
                for v in r:
                    if v[0] > 0:
                        sparse.append((k, sign, width, cut, *v))
    return (
        pd.DataFrame(event, columns="kic sign width index q bk z loss sap se".split()),
        pd.DataFrame(sparse, columns="kic sign width split".split() + COLS),
        pd.DataFrame(stats, columns="kic sign width split valid seeds trials".split()),
    )


def summarize(S, keep=5):
    parts = []
    for _, g in S.groupby(["kic", "sign", "split"]):
        trial = []
        for z in g.sort_values("score", ascending=False).itertuples():
            if any(abs(z.period / p - 1) < 0.002 for p in trial):
                continue
            trial.append(z.period)
            parts.append([*z[1:], len(trial)])
            if len(trial) == keep:
                break
    return pd.DataFrame(parts, columns=[*S.columns, "rank"])


def singles(E, keep=12):
    parts = []
    for _, g in E.groupby(["kic", "sign"]):
        accepted = []
        for z in g.sort_values("z", ascending=False).itertuples():
            if any(abs(z.bk - t) < 1 for t in accepted):
                continue
            accepted.append(z.bk)
            parts.append([*z[1:], len(accepted)])
            if len(accepted) == keep:
                break
    return pd.DataFrame(parts, columns=[*E.columns, "rank"])


def main():
    l = lib()
    g, timing = load_catalog()
    watch = "--watch" in sys.argv
    while True:
        done = 0
        for k in pd.read_csv(ROOT / "priority.csv").kepid:
            if not (ROOT / f"{k}.receipt").exists():
                continue
            if (ROOT / f"{k}.count").exists():
                continue
            X = load(k)
            d = distance(X[0], g[k], timing)
            m = d > 1
            A = compute(X, m, l)
            E, S, T = evaluate(A, l, k)
            F = singles(E)
            V = summarize(S)
            for suf, o in [("single", F), ("pair", V), ("tally", T)]:
                o.to_csv(ROOT / f"{k}.{suf}", index=False, float_format="%.10g")
            print(
                k,
                X.shape[-1],
                m.sum(),
                round(F.z.max(), 2),
                round(V.score.max(), 2),
                T.trials.sum(),
                flush=True,
            )
            (ROOT / f"{k}.count").write_text(f"{k},{X.shape[-1]},{m.sum()}\n")
            done += 1
        if not watch or (ROOT / "stop").exists():
            return
        time.sleep(8 if done == 0 else 1)


if __name__ == "__main__":
    main()
