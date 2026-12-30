"""Compact interpolation table for differential timing models."""

from pathlib import Path

import numpy as np
import pandas as pd

from clock_basis import coords, predict_time
from obtain import D
from transfer import for_each
from translate import discrepancy


def main():
    B = np.load(D / "clock.npy")
    # Approximately one knot per day, with extra knots on both sides of large gaps.
    edges = np.where(np.diff(B[:, 0]) > 2)[0]
    use = np.unique(np.r_[np.arange(0, len(B), 52), len(B) - 1, edges, edges + 1])
    thin = B[use].copy()
    np.savetxt(
        "sample_clock.csv",
        thin,
        delimiter=",",
        fmt=["%d", "%.9f", "%.10f", "%.10f", "%.10f"],
        header="cadence,spacecraft_days,X,Y,Z",
        comments="",
    )
    thin = np.loadtxt("sample_clock.csv", delimiter=",", skiprows=1)
    kois = pd.read_csv(D / "koi.csv", low_memory=False)
    kois.index = kois.kepoi_name.str[1:].astype(float)
    prepare = pd.read_csv("transfer.csv").query("screen or p_bonf<.05").set_index("koi")
    records = []
    times = []
    for k, r, d in for_each():
        if k not in prepare.index:
            continue
        s = prepare.loc[k]
        h = kois.loc[k]
        u = coords(h.ra, h.dec)
        timing_error = (
            (
                np.interp(d["t"], predict_time(thin, u), thin[:, 0])
                - np.interp(d["t"], predict_time(B, u), B[:, 0])
            )
            * 29.4244
            * 60.0
        )
        take = np.argmax(abs(timing_error))
        times.append((k, d["t"][take]))
        records.append(
            {
                "koi": k,
                "kic": h.kepid,
                "name": h.kepler_name,
                "ra": h.ra,
                "dec": h.dec,
                "n": len(d["t"]),
                "first": min(d["t"]),
                "last": max(d["t"]),
                "trained_sin_s": s.trained_sin_s,
                "trained_cos_s": s.trained_cos_s,
                "max_interp_s": max(abs(timing_error)),
                "screen": s.screen,
                "p_bonf": s.p_bonf,
            }
        )
    df = pd.DataFrame(records)
    df.to_csv("models.csv", index=False, float_format="%.13g")
    print(len(df), len(thin), df.max_interp_s.max())
    print([discrepancy(k, float(t), Path.cwd()) for k, t in times[:2]])


if __name__ == "__main__":
    main()
