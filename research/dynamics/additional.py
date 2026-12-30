"""Blind residual BLS interval scan with an inverted-flux control."""

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

from pulsator import whiten


def make_input(kic):
    data = whiten(kic)
    t, y, m, _m1, _e, _q, _c, o, _ps = data
    r = y - m
    med = np.median(r[o])
    sig = np.median(abs(r[o] - med)) * 1.4826
    use = o & (abs(r - med) < 7 * sig)
    return t[use], r[use] - med, sig


def search(t, y, sig):
    scans = []
    for start, stop, d in [
        (0.55, 4.0, 1.45),
        (4.0, 20.0, 2.0),
        (20.0, 110.0, 3.0),
        (110.0, 360.0, 4.0),
    ]:
        hs = d * np.array([1, 1.5, 2, 3]) / 24
        p = np.exp(np.arange(np.log(start), np.log(stop), 0.4 * hs[0] / np.ptp(t)))
        result = BoxLeastSquares(t, y, dy=sig).power(
            p, hs, method="fast", objective="snr", oversample=4
        )
        df = pd.DataFrame(
            {
                k: result[k]
                for k in ("period", "depth", "depth_snr", "duration", "transit_time")
            }
        )
        scans.append(df)
    return pd.concat(scans, ignore_index=True)


def rank(t, y, x):
    out = []
    for row in x.nlargest(5000, "depth_snr").itertuples():
        p, a, h = row.period, row.transit_time, row.duration
        if any(abs(p / b["period"] - 1) < 0.003 for b in out):
            continue
        r = t - a
        n = np.rint(r / p).astype(int)
        inside = abs(r - n * p) < 0.5 * h
        z = pd.Series(-y[inside]).groupby(n[inside]).agg(["size", "mean", "sum"])
        valid = z[z["size"] >= 2]
        norm = np.std(y)
        rem = inside.sum() - z.loc[z["sum"].idxmax(), "size"]
        loo = (z["sum"].sum() - z["sum"].max()) / max(1, np.sqrt(rem)) / norm
        out.append(
            {
                "period": p,
                "epoch": a,
                "duration": h * 24,
                "depth": row.depth,
                "formal": row.depth_snr,
                "n": len(z),
                "n2": len(valid),
                "support": sum(valid["mean"] > 0),
                "leave_peak": loo,
            }
        )
        if len(out) == 20:
            break
    return pd.DataFrame(out)


def run_search():
    summary = []
    peaks = []
    for kic in [11013201, 11069176]:
        t, y, sig = make_input(kic)
        for sign in [1, -1]:
            print("start", kic, sign, len(t), sig, flush=True)
            s = search(t, y * sign, sig)
            df = rank(t, y * sign, s)
            df["kic"] = kic
            df["sign"] = sign
            peaks.append(df)
            summary.append(
                {
                    "kic": kic,
                    "sign": sign,
                    "n": len(t),
                    "sig_ppm": sig,
                    "periods": len(s),
                    "formal_peak": df.formal.max(),
                }
            )
            print(df.head().round(3).to_string(index=False), flush=True)
            pd.DataFrame(summary).to_csv(
                "extra_search.csv", index=False, float_format="%.7g"
            )
            pd.concat(peaks).to_csv(
                "extra_peaks.csv", index=False, float_format="%.10g"
            )


if __name__ == "__main__":
    run_search()
