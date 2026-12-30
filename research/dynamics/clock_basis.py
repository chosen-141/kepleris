"""Predict true LC sample number by projecting measured time corrections on the sky."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from archival import base
from obtain import ROOT, D, receipts, retrieve


def coords(ra, dec):
    a, b = np.radians([ra, dec])
    return np.array([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)])


refs = [1718189, 8394721, 11013201]
tests = [11069176, 12154526]


def reference_files():
    if (ROOT / "clock_sources.csv").is_file():
        table = pd.read_csv(ROOT / "clock_sources.csv")
        files = dict(zip(table.file, table.url))
        retrieve(files)
        receipts(files, "clock_sources.csv")
        return
    K = refs[:2] + tests[1:]
    files = {}
    for tab in ["products0", "products1"]:
        for r in pd.read_csv(ROOT.parent / "newplanets" / (tab + ".csv")).itertuples():
            if (
                int(r.file[4:13]) in K
                and r.file.endswith("llc.fits")
                and "-2009131105131" not in r.file
            ):
                files[r.file] = (
                    base
                    + "lightcurves/"
                    + r.file[4:8]
                    + "/"
                    + r.file[4:13]
                    + "/"
                    + r.file
                )
    assert len(files) == 51
    retrieve(files)
    receipts(files, "clock_sources.csv")


def samples(k):
    allrows = []
    for h in sorted(D.glob(f"kplr{k:09d}*llc.fits")):
        with fits.open(h) as f:
            if f[0].header["QUARTER"] == 0:
                continue
            a = f[1].data
            sky = coords(f[0].header["RA_OBJ"], f[0].header["DEC_OBJ"])
            allrows.append(np.column_stack([a["CADENCENO"], a["TIME"], a["TIMECORR"]]))
    g = np.concatenate(allrows)
    return pd.DataFrame(g, columns=["cad", "t", "corr"]).dropna().set_index("cad"), sky


def predict_time(basis, s):
    return basis[:, 1] + basis[:, 2:] @ s


def model():
    reference_files()
    data = [samples(k) for k in refs]
    frame = pd.concat(
        [
            d.rename(columns={"t": k, "corr": "c" + str(k)})
            for k, (d, s) in enumerate(data)
        ],
        axis=1,
    ).dropna()
    U = np.array([s for d, s in data])
    t = frame[0] - frame.c0
    pos = np.linalg.solve(U, frame[["c0", "c1", "c2"]].values.T).T
    B = np.column_stack((frame.index, t, pos))
    flat = np.polyfit(B[:, 0], t, 1)
    assert np.all(np.diff(B[:, 0]) > 0)
    summary = {
        "common_cadences": len(t),
        "cadence_minutes": flat[0] * 1440,
        "offset": flat[1],
        "start": float(min(t)),
        "end": float(max(t)),
    }
    for k in tests:
        g, s = samples(k)
        axis = predict_time(B, s)
        keep = (g.t >= min(axis)) & (g.t <= max(axis))
        err = (np.interp(g.t[keep], axis, B[:, 0]) - g.index[keep]) * flat[0] * 86400
        print(k, len(err), np.percentile(abs(err), [50, 99, 100]))
        summary[str(k)] = {
            "n": len(err),
            "p50_abs_s": np.percentile(abs(err), 50),
            "p99_abs_s": np.percentile(abs(err), 99),
            "max_abs_s": np.max(abs(err)),
        }
    Path("clock.json").write_text(json.dumps(summary, indent=2) + "\n")
    np.save(D / "clock.npy", B)


if __name__ == "__main__":
    model()
