"""Reproduce the 2-minute flag sample from the paired-sector manifests."""

from pathlib import Path
import argparse
import pandas as pd
import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
C = ROOT.parent / "coolstars"
E = C / "extension"


def read(path):
    columns = [
        "TIME",
        "PDCSAP_FLUX",
        "SAP_FLUX",
        "SAP_BKG",
        "MOM_CENTR1",
        "MOM_CENTR2",
        "POS_CORR1",
        "POS_CORR2",
        "PDCSAP_FLUX_ERR",
        "QUALITY",
    ]
    a = fits.getdata(path)
    return np.column_stack([a[k] for k in columns]).astype(float)


def mad(x):
    return 1.4826 * np.nanmedian(abs(x - np.nanmedian(x)))


def flags():
    cohort = pd.read_csv(C / "cohort.csv").set_index("tic")
    A = []
    for name in ("search", "check"):
        f = pd.read_csv(E / f"{name}_pulses.csv")
        f["filename"] = cohort.loc[f.tic, name].values
        f["sector"] = f.filename.str.split("-").str[1].str[1:].astype(int)
        A.append(f)
    return pd.concat(A, ignore_index=True)


def process(base, cache):
    cache.mkdir(parents=True, exist_ok=True)
    G = flags()
    assert len(G) == 766
    props = []
    for fn, g in G.groupby("filename"):
        a = read(base / fn)
        a = a[(a[:, 9] == 0) & np.isfinite(a[:, :3]).all(1)]
        t = a[:, 0]
        p, s = a[:, 1:3].T
        pmed, smed = np.median(p), np.median(s)
        perr = mad(np.diff(p)) / np.sqrt(2)
        serr = mad(np.diff(s)) / np.sqrt(2)
        for r in g.itertuples():
            i = np.argmin(abs(t - r.btjd))
            assert abs(t[i] - r.btjd) < 1.0e-5
            u = (t - t[i]) * 1440
            k = abs(u) < 360.8
            H = a[k].copy()
            H[:, 0] = u[k]
            np.save(cache / f"{r.Index}.npy", H)
            pre = (u > -80.5) & (u < -14.5)
            z = np.median(p[pre])
            vs = np.median(s[pre])
            span = (u > -0.5) & (u < 140.5)
            size = span.sum()
            space = np.max(np.diff(u[span])) if size > 2 else 1e3
            props.append(
                (
                    r.Index,
                    r.tic,
                    r.sector,
                    t[i],
                    r.pdc_pct,
                    (p[i] - z) / z,
                    (s[i] - vs) / vs,
                    perr / pmed,
                    serr / smed,
                    (p[i] - z) / perr,
                    (s[i] - vs) / serr,
                    size,
                    space,
                )
            )
    h = pd.DataFrame(
        props,
        columns="event tic sector time flag_pct rise saprise noise sapnoise peak_z sap_z n gap".split(),
    ).sort_values("event")
    h["used"] = (
        (h.peak_z > 20) & (h.sap_z > 20) & (h.rise > 0.03) & (h.n >= 64) & (h.gap < 6.1)
    )
    h.to_csv(cache / "all.csv", index=False, float_format="%.10g")
    print(h.groupby("sector").used.agg(["sum", "size"]))
    print(len(h), h.tic.nunique(), G.filename.nunique())
    print(h[h.used].tic.nunique(), G.loc[h.used.values, "filename"].nunique())
    print(h[h.used].nlargest(12, "peak_z").round(4).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("base", type=Path)
    p.add_argument("cache", type=Path)
    a = p.parse_args()
    process(a.base, a.cache)
