"""Audit each repeat against five catalogs and against smooth variability on its own fold."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from acquire import HERE
from analyze import events, process, stats
from audit192 import K
from shape192 import TRIALS


def distance(ra, dec, g):
    return 3600 * np.hypot((g.ra - ra) * np.cos(np.deg2rad(dec)), g.dec - dec)


def catalogs(root):
    Koi = pd.read_csv(root / "koi.csv", low_memory=False)
    T = pd.read_csv(root / "tce.csv", low_memory=False)
    ps = pd.read_csv(root / "ps")
    toi = pd.read_csv(root / "toi")
    eb = (
        pd.read_csv(root / "variables", comment="#", sep="\t", dtype=str)
        .iloc[2:]
        .copy()
    )
    for name in ["Per", "_RA", "_DE"]:
        eb[name] = pd.to_numeric(eb[name].str.strip(), errors="coerce")
    eb = eb.rename(columns={"_RA": "ra", "_DE": "dec"})
    return {"KOI": Koi, "TCE": T, "PS": ps, "TOI": toi, "EB": eb}


def main(root):
    tables = catalogs(root)
    checks = []
    X = pd.read_csv(HERE / "repeat.csv")
    extra = pd.DataFrame(
        [
            {"kic": K, "sign": 1, "rank": name, "period": p, "epoch": e, "days": h}
            for name, p, e, h in TRIALS[1:]
        ]
    )
    X = pd.concat([X, extra], ignore_index=True)
    positions = pd.read_csv(HERE / "cohort.csv").set_index("kepid")
    rows = []
    profiles = []
    for k, g in X.groupby("kic"):
        pos = positions.loc[k]
        local = {}
        for label, ref, col in [
            ("KOI", "kepoi_name", "koi_period"),
            ("TCE", "kepid", "tce_period"),
            ("PS", "pl_name", "pl_orbper"),
            ("TOI", "toi", "pl_orbper"),
            ("EB", "KIC", "Per"),
        ]:
            table = tables[label]
            sep = distance(pos.ra, pos.dec, table)
            subset = table[sep < 60]
            local[label] = subset[col].dropna().values
            for j, r in subset.iterrows():
                checks.append([k, label, r[ref], r[col], sep.loc[j]])
        koi = tables["KOI"]
        Y = np.load(root / f"{k}.npz")["X"]
        t, q, y, a, s = process(Y, koi[koi.kepid == k])
        for r in g.itertuples():
            y0 = r.sign * y
            p = r.period
            h = r.days
            e = r.epoch
            phase = ((t - e) / p + 0.5) % 1 - 0.5
            inside = abs(phase) < h / (2 * p)
            # Remove two smooth harmonics fitted outside the proposed event.
            gmat = np.column_stack(
                [
                    np.ones(len(t)),
                    *[
                        f(2 * np.pi * j * phase)
                        for j in [1, 2]
                        for f in [np.sin, np.cos]
                    ],
                ]
            )
            outer = ~inside
            theta = np.linalg.lstsq(gmat[outer], y0[outer], rcond=None)[0]
            trend = gmat @ theta
            smooth = trend.max() - trend.min()
            adjusted = y0 - trend
            Z = events(np.stack([t, q, adjusted, a, s]), p, e, h)
            Z0 = events(np.stack([t, q, y0, a, s]), p, e, h)
            hours = 24 * h
            # Upper duration scale for a central circular orbit using catalog parameters.
            star = koi[koi.kepid == k].iloc[0]
            central = 1.817 * p ** (1 / 3) * star.koi_srad / star.koi_smass ** (1 / 3)
            pri = []
            for vals in local.values():
                pri.append(np.min(abs(vals / p - 1)) if len(vals) else np.nan)
            rows.append(
                [
                    k,
                    r.sign,
                    r.rank,
                    p,
                    hours,
                    central,
                    hours / central,
                    smooth,
                    stats(Z0)[1],
                    stats(Z0)[3],
                    stats(Z)[1],
                    stats(Z)[3],
                    *pri,
                ]
            )
            for j in range(-25, 25):
                m = (phase >= j * 0.02) & (phase < (j + 1) * 0.02)
                if m.any():
                    profiles.append(
                        [
                            k,
                            r.sign,
                            r.rank,
                            0.01 + 0.02 * j,
                            y0[m].mean(),
                            np.std(y0[m]) / m.sum() ** 0.5,
                        ]
                    )
    C = pd.DataFrame(checks, columns=["kic", "category", "id", "period", "sep_arcsec"])
    C.to_csv(HERE / "context.csv", index=False, float_format="%.10g")
    A = pd.DataFrame(
        rows,
        columns=[
            "kic",
            "sign",
            "rank",
            "days",
            "hours",
            "central_hours",
            "relative",
            "smooth_ppm",
            "raw_depth",
            "raw_z",
            "adjusted_depth",
            "adjusted_z",
            "koi_delta",
            "tce_delta",
            "ps_delta",
            "toi_delta",
            "eb_delta",
        ],
    )
    print(A.iloc[:, :12].round(3).to_string(index=False))
    A.to_csv(HERE / "veto.csv", index=False, float_format="%.8g")
    pd.DataFrame(
        profiles, columns=["kic", "sign", "rank", "phase", "contrast", "sem"]
    ).to_csv(HERE / "folds.csv", index=False, float_format="%.6g")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
