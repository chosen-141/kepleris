"""Independent local diagnostics for Kepler-192 after the fixed holdout test."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from analyze import HERE, events, paths, process, step

K = 9146018
P, E, H = 37.77757492918044, 143.25865623191635, 0.2043365


def offset(t, p, e):
    return (t - e + 0.5 * p) % p - 0.5 * p


def catalog(root):
    k = pd.read_csv(root / "koi.csv", low_memory=False)
    return k[k.kepid == K]


def known(root):
    key = pd.read_csv(
        root / "times",
        sep="\t",
        comment="#",
        dtype=str,
        usecols=["KOI", "tn", "O-C", "Over", "Out", "f_O-C", "e_O-C"],
    ).iloc[2:]
    key = key[key.KOI.str.strip().isin(["584.01", "584.02", "584.03"])].copy()
    for col in ["KOI", "tn", "O-C", "Over", "Out", "e_O-C"]:
        key[col] = pd.to_numeric(key[col])
    key["bkjd"] = key.tn + 67.0 + key["O-C"] / 1440.0
    key["usable"] = (
        key.Out.eq(0) & key.Over.eq(0) & key["f_O-C"].ne("*") & (key["e_O-C"] > 0)
    )
    key.to_csv(HERE / "observed192.csv", index=False, float_format="%.10g")
    return key


def good(t, kois, tt=None, scale=1.05):
    distance = np.full(len(t), np.inf)
    for r in kois.itertuples():
        dur = r.koi_duration / 24.0
        distance = np.minimum(
            distance, abs(offset(t, r.koi_period, r.koi_time0bk)) / dur
        )
        if tt is not None:
            b = tt[tt.KOI == float(r.kepoi_name[1:])].bkjd.values
            if not len(b):
                continue
            j = np.searchsorted(b, t)
            for m in (j, j - 1):
                distance = np.minimum(distance, abs(t - b[m.clip(0, len(b) - 1)]) / dur)
    return distance


def load(root):
    rows = []
    for file in paths(root, K):
        with fits.open(file, memmap=False) as f:
            q = f[0].header["QUARTER"]
            d = f[1].data
            vals = {
                col: d[col].astype(float)
                for col in (
                    "TIME",
                    "PDCSAP_FLUX",
                    "SAP_FLUX",
                    "SAP_BKG",
                    "MOM_CENTR1",
                    "MOM_CENTR2",
                    "POS_CORR1",
                    "POS_CORR2",
                )
            }
            g = pd.DataFrame(vals)
            g["quality"] = d["SAP_QUALITY"]
            g["quarter"] = q
            g["channel"] = f[0].header["CHANNEL"]
            g["crowd"] = f[1].header["CROWDSAP"]
            for col in ("PDCSAP_FLUX", "SAP_FLUX", "SAP_BKG"):
                g[col] = 1e6 * (g[col] / g[col].median() - 1.0)
            rows.append(g)
    return pd.concat(rows, ignore_index=True)


def prep(data, kois, tt):
    t = data.TIME.values
    data["distance"] = good(t, kois)
    data["distance_ttv"] = good(t, kois, tt)
    data["check"] = data.quarter.isin([3, 6, 9, 12, 15])
    m = (data.quality == 0) & np.isfinite(data.TIME + data.PDCSAP_FLUX + data.SAP_FLUX)
    return data.loc[m].reset_index(drop=True)


def fit_events(X, p=P, e=E, h=H, side=(0.75, 1.75), order=1):
    ycols = [
        "PDCSAP_FLUX",
        "SAP_FLUX",
        "SAP_BKG",
        "MOM_CENTR1",
        "MOM_CENTR2",
        "POS_CORR1",
        "POS_CORR2",
    ]
    tag = ["cycle", "q", "channel", "check", "n", "left", "right", "closest", "crowd"]
    t = X.TIME.to_numpy()
    A = X[ycols].to_numpy()
    row = []
    profiles = []
    for n in np.arange(
        np.floor((t.min() - e) / p), np.ceil((t.max() - e) / p) + 1
    ).astype(int):
        c = e + p * n
        k = slice(*np.searchsorted(t, [c - h * side[1], c + h * side[1]]))
        d = t[k] - c
        core = abs(d) < h / 2
        base = abs(d) > h * side[0]
        L, R = (base & (d < 0)).sum(), (base & (d > 0)).sum()
        if core.sum() < max(2, 0.45 * h / step) or min(L, R) < max(order + 1, 2):
            continue
        W = A[k]
        i = X.iloc[k]
        M = np.vander(d, N=order + 1)
        b = np.linalg.lstsq(M[base], W[base], rcond=None)[0]
        Z = M @ b - W
        y = Z[core].mean(0)
        row.append(
            [
                n,
                i.quarter.iloc[0],
                i.channel.iloc[0],
                i.check.iloc[0],
                core.sum(),
                L,
                R,
                i.distance_ttv.values[core].min(),
                i.crowd.iloc[0],
                *y,
            ]
        )
        profiles.append(np.column_stack([np.full(len(t[k]), n), d, Z[:, 0], Z[:, 1]]))
    return pd.DataFrame(row, columns=tag + ycols), np.vstack(profiles)


def report(D):
    y = D.PDCSAP_FLUX.to_numpy()
    a = D.SAP_FLUX.to_numpy()
    if len(y) < 2:
        return [len(y)] + [np.nan] * 8
    mu = y.mean()
    return [
        len(y),
        mu,
        y.std(ddof=1) / np.sqrt(len(y)),
        mu / y.std(ddof=1) * np.sqrt(len(y)),
        a.mean(),
        np.median(y),
        int(sum(y > 0)),
        np.delete(y, y.argmax()).mean(),
        np.mean(y - 1.0 * a),
    ]


def diagnostics(root):
    kois = catalog(root)
    tt = known(root)
    data = load(root)
    X = prep(data, kois, tt)
    print(
        kois[
            [
                "kepoi_name",
                "koi_period",
                "koi_duration",
                "koi_time0bk",
                "koi_depth",
                "koi_smass",
                "koi_srad",
            ]
        ]
    )
    print(tt.groupby("KOI")["O-C"].agg(["min", "max", "count"]))
    labels = [
        "n",
        "mean",
        "sem",
        "snr",
        "sap",
        "median",
        "positive",
        "drop_max",
        "pdc_minus_sap",
    ]
    rows = []
    for kind, mask, mult, side, order in [
        ("direct", "distance", 1.05, (0.75, 1.75), 1),
        ("observed", "distance_ttv", 1.05, (0.75, 1.75), 1),
        ("wide_mask", "distance_ttv", 1.6, (0.75, 1.75), 1),
        ("double_mask", "distance_ttv", 2, (0.75, 1.75), 1),
        ("near", "distance_ttv", 1.05, (0.65, 1.4), 1),
        ("wide", "distance_ttv", 1.05, (0.9, 2.6), 1),
        ("far", "distance_ttv", 1.05, (1.2, 4.0), 1),
        ("quad", "distance_ttv", 1.05, (0.75, 2.6), 2),
        ("cubic", "distance_ttv", 1.05, (0.75, 3.5), 3),
    ]:
        D, Z = fit_events(X[X[mask] > mult], side=side, order=order)
        rows.append([kind, *report(D)])
        if kind == "observed":
            D.to_csv(HERE / "events192.csv", index=False, float_format="%.10g")
            for name, cut in [
                ("train", ~D.check),
                ("check", D.check),
                ("odd", D.cycle % 2 == 1),
                ("even", D.cycle % 2 == 0),
                ("early", D.q <= 9),
                ("late", D.q > 9),
            ]:
                rows.append([name, *report(D[cut])])
            for g, d in D.groupby("channel"):
                rows.append(["channel_" + str(g), *report(d)])
            for shift in [-0.5, -0.25, 0.25]:
                d, _ = fit_events(X[X[mask] > mult], e=E + P * shift)
                rows.append([f"phase_{shift}", *report(d)])
            print(
                D[
                    [
                        "cycle",
                        "q",
                        "channel",
                        "check",
                        "n",
                        "left",
                        "right",
                        "closest",
                        "PDCSAP_FLUX",
                        "SAP_FLUX",
                    ]
                ]
                .round(2)
                .to_string(index=False)
            )
            aux = []
            for name in [
                "PDCSAP_FLUX",
                "SAP_FLUX",
                "SAP_BKG",
                "MOM_CENTR1",
                "MOM_CENTR2",
                "POS_CORR1",
                "POS_CORR2",
            ]:
                s = D[name].dropna()
                aux.append([name, len(s), s.mean(), s.sem(), s.mean() / s.sem()])
            pd.DataFrame(aux, columns=["column", "n", "mean", "se", "ratio"]).to_csv(
                HERE / "aux192.csv", index=False, float_format="%.10g"
            )
            np.save(root / "profile192.npy", Z)
            bins = []
            for i in range(-17, 18):
                m = abs(Z[:, 1] - step * i) < step / 2
                z = Z[m, 2]
                bins.append(
                    [
                        i * step * 24,
                        m.sum(),
                        z.mean(),
                        z.std(ddof=1) / np.sqrt(len(z)),
                        Z[m, 3].mean(),
                    ]
                )
            pd.DataFrame(bins, columns=["hours", "n", "mean", "sem", "sap"]).to_csv(
                HERE / "profile192.csv", index=False, float_format="%.10g"
            )
    Y = np.load(root / f"{K}.npz")["X"]
    for width in [0.6, 1, 1.5, 2.0, 3.0]:
        Z = events(process(Y, kois, width), P, E, H)
        rows.append(
            [
                f"median_{width}",
                *report(pd.DataFrame({"PDCSAP_FLUX": Z[1], "SAP_FLUX": Z[2]})),
            ]
        )
    table = pd.DataFrame(rows, columns=["case", *labels])
    table.to_csv(HERE / "vet192.csv", index=False, float_format="%.10g")
    print(table.round(2).to_string(index=False))
    X.to_pickle(root / "x192.pkl")


if __name__ == "__main__":
    diagnostics(Path(sys.argv[1]))
