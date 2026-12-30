"""Photometric and alias tests for individual anomalies in the signed response."""

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.signal import find_peaks, savgol_filter

from obtain import D


def raw(kic=11013201, source="PDCSAP_FLUX", cad="llc"):
    chunks = []
    for v in pd.read_csv("products.csv").itertuples():
        if v.kic != kic or cad not in v.file:
            continue
        with fits.open(D / v.file) as f:
            a = f[1].data
            keep = (a["SAP_QUALITY"] == 0) & np.isfinite(
                a["TIME"] + a["PDCSAP_FLUX"] + a["SAP_FLUX"]
            )
            t, y, err = [
                a[col][keep].astype(float) for col in ["TIME", source, source + "_ERR"]
            ]
            mu = np.median(y)
            chunks.append(
                np.column_stack(
                    [
                        t,
                        (y / mu - 1) * 1e6,
                        err / mu * 1e6,
                        np.full(len(y), v.quarter),
                        a["CADENCENO"][keep],
                    ]
                )
            )
    return np.concatenate(chunks).T


def catalog(kic):
    return list(
        pd.read_csv(D / "multis.csv")
        .query("kepid==@kic")
        .sort_values("KOI")
        .itertuples()
    )


def near(t, u):
    return (t - u.t0 + u.p / 2) % u.p - u.p / 2


def baseline(t, y, qn, planets, sc=1):
    o = ~np.any([abs(near(t, p)) < 0.8 * p.h for p in planets], axis=0)
    trend = np.zeros_like(y)
    for q in np.unique(qn):
        keep = qn == q
        x = t[keep]
        z = y[keep]
        j = o[keep]
        grid = np.linspace(x.min(), x.max(), int((x.max() - x.min()) * 49 * sc) + 1)
        a = np.interp(grid, x[j], z[j])
        sm = savgol_filter(a, 181 * sc // 2 * 2 + 1, 2)
        trend[keep] = np.interp(x, grid, sm)
    return y - trend, o


def spec(t, y):
    ls = LombScargle(t, y)
    f, power = ls.autopower(
        minimum_frequency=0.4, maximum_frequency=24.46, samples_per_peak=8
    )
    ix = find_peaks(power, distance=17)[0]
    k = ix[np.argsort(-power[ix])[:30]]
    return f[k], np.sqrt(2 * power[k]) * np.std(y)


def explore():
    for kic in [11013201, 11069176]:
        t, y, err, q, _cad = raw(kic)
        ps = catalog(kic)
        z, o = baseline(t, y, q, ps)
        o &= abs(z) < 8 * np.std(z)
        print(kic, len(t), np.std(y), np.std(z[o]), np.median(err))
        for p in ps:
            print(p.p, "depth", -z[abs(near(t, p)) < 0.4 * p.h].mean())
        if kic == 11013201:
            f, a = spec(t[o], z[o])
            pu, pv = ps[0].p, ps[1].p
            print("f,amp,offset principal,offset second,alias timing")
            for m, u in zip(f, a):
                print(
                    "{:.7f} {:.2f} {:.4f} {:.4f} {:.4f}".format(
                        m,
                        u,
                        m * pu - round(m * pu),
                        m * pv - round(m * pv),
                        (
                            abs(m * pu - round(m * pu))
                            - abs(2 * pu / pv - round(2 * pu / pv))
                        )
                        * np.ptp(t)
                        / pu,
                    )
                )


if __name__ == "__main__":
    explore()
