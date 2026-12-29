"""Test the Kepler-192 folds at fixed centers in independent TESS and overlapping Kepler products."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from acquire import HERE
from audit192 import K, catalog, good


def read(root):
    inputs = pd.read_csv(HERE / "followup.csv")
    rows = []
    ledger = []
    for r in inputs.itertuples():
        if r.sha256 == "failed" or not r.file.endswith(".fits"):
            continue
        with fits.open(root / r.file, memmap=False) as f:
            d = f[1].data
            sc = r.file.startswith("kplr")
            mission = "Kepler_SC" if sc else "TESS"
            key = "KEPLERID" if sc else "TICID"
            assert f[0].header[key] == (K if sc else 158626833)
            q = f[0].header["QUARTER" if sc else "SECTOR"]
            t = d["TIME"].astype(float) + (0 if sc else 2167)
            y = d["PDCSAP_FLUX"].astype(float)
            a = d["SAP_FLUX"].astype(float)
            u = (d["SAP_QUALITY" if sc else "QUALITY"] == 0) & np.isfinite(t + y + a)
            v = np.nanmedian(np.diff(t))
            y, a = [1e6 * (x[u] / np.median(x[u]) - 1) for x in (y, a)]
            t = t[u]
            noise = 1.4826 * np.median(abs(np.diff(y))) / np.sqrt(2.0)
            ledger.append([r.file, mission, q, len(t), min(t), max(t), 1440 * v, noise])
            rows.append(
                pd.DataFrame(
                    {"mission": mission, "q": q, "t": t, "y": y, "a": a, "step": v}
                )
            )
    L = pd.DataFrame(
        ledger,
        columns=["file", "group", "q", "n", "first", "last", "cadence_min", "noise"],
    )
    L.to_csv(HERE / "coverage192.csv", index=False, float_format="%.11g")
    return pd.concat(rows, ignore_index=True).sort_values("t")


def run(root):
    X = read(root)
    KOI = catalog(root)
    EPH = pd.read_csv(HERE / "fits192.csv").query('fit=="profile"')
    trial = {r.signal: (r.days, r.epoch, r.hours / 24) for r in EPH.itertuples()}
    for u in KOI.itertuples():
        trial[u.kepoi_name] = (u.koi_period, u.koi_time0bk, u.koi_duration / 24)
    jack = pd.read_csv(HERE / "delete192.csv")
    records = []
    for group, x in X.groupby("mission"):
        for target, (p, e, h) in trial.items():
            subset = KOI[KOI.kepoi_name != target]
            mask = good(x.t.to_numpy(), subset) > 1.05
            z = x[mask]
            t = z.t.values
            cycles = np.rint((t - e) / p).astype(int)
            dt = t - e - cycles * p
            for n in np.unique(cycles[abs(dt) < 1.75 * h]):
                watch = (cycles == n) & (abs(dt) < 1.75 * h)
                v = np.median(z.step.values[watch])
                b = (abs(dt) > 0.75 * h) & watch
                m = (abs(dt) < 0.5 * h) & watch
                nl, nr = (b & (dt < 0)).sum(), (b & (dt > 0)).sum()
                ok = m.sum() >= 0.4 * h / v and min(nl, nr) >= 15
                depth = sap = se = np.nan
                avail, zq = len(z[m]), z.q.values[watch][0]
                if ok:
                    A = np.vander(dt[b], 2)
                    Z = np.vander(dt[m], 2)
                    flux = z[["y", "a"]].values
                    beta = np.linalg.lstsq(A, flux[b], rcond=None)[0]
                    depth, sap = (Z @ beta - flux[m]).mean(0)
                    w = Z.mean(axis=0)
                    se = np.std(flux[b, 0] - A @ beta[:, 0], ddof=2) * np.sqrt(
                        1 / m.sum() + w @ np.linalg.pinv(A.T @ A) @ w
                    )
                J = jack[jack.trial == target]
                err = (
                    (J.epoch + n * J.period).std(ddof=0) * np.sqrt(len(J) - 1) * 24
                    if len(J)
                    else np.nan
                )
                records.append(
                    [
                        group,
                        target,
                        n,
                        e + n * p,
                        zq,
                        err,
                        nl,
                        nr,
                        avail,
                        ok,
                        depth,
                        sap,
                        se,
                    ]
                )
    R = pd.DataFrame(
        records,
        columns=[
            "group",
            "target",
            "n",
            "bkjd",
            "q",
            "ephem_err_h",
            "nl",
            "nr",
            "samples",
            "usable",
            "pdc",
            "sap",
            "white",
        ],
    )
    R.to_csv(HERE / "audit_cadence192.csv", index=False, float_format="%.10g")
    results = []
    for (g, target), v in R.groupby(["group", "target"]):
        w = v[v.usable]
        results.append(
            [
                g,
                target,
                len(v),
                len(w),
                w.pdc.mean(),
                w.pdc.sem(),
                w.sap.mean(),
                np.linalg.norm(w.white) / len(w) if len(w) else np.nan,
                w.ephem_err_h.median(),
            ]
        )
    A = pd.DataFrame(
        results,
        columns=[
            "group",
            "target",
            "touched",
            "usable",
            "pdc",
            "sem",
            "sap",
            "white",
            "timing_h",
        ],
    )
    A.to_csv(HERE / "summary_cadence192.csv", index=False, float_format="%.9g")
    print(A.round(2).to_string(index=False))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
