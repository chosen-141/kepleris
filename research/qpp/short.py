"""Short flash scan on all good samples of the new fast-cadence series."""

from series import read, flags, ROOT, mad
import bottleneck as bn
from scipy.signal import find_peaks
import numpy as np
import pandas as pd
from pathlib import Path
import argparse


def windows(y, size):
    return bn.move_median(np.pad(y, size // 2, mode="edge"), size)[size - 1 :]


def one(fn, cache, original):
    tic = int(fn.split("-")[2])
    sector = int(fn.split("-")[1][1:])
    H = read(cache / fn)
    V = H[(H[:, 9] == 0) & np.isfinite(H[:, :3]).all(1)]
    t, f, s = V[:, :3].T
    u = 1440 * (t - t[0])
    p = f / windows(f, 181) - 1
    a = s / windows(s, 181) - 1
    sig = mad(np.diff(p)) / np.sqrt(2)
    sd = mad(np.diff(a)) / np.sqrt(2)
    before = original[(original.tic == tic) & (original.sector == sector)]
    records = []
    for sign in (1, -1):
        y, z = sign * p, sign * a
        peaks = find_peaks(y, height=10 * sig, prominence=8 * sig, distance=36)[0]
        for i in peaks:
            if i < 31 or i >= len(u) - 31:
                continue
            v = u[i - 30 : i + 31] - u[i]
            if (
                np.diff(v[27:34]).max() > 0.51
                or np.diff(v[27:46]).max() > 1.1
                or v[0] < -19
            ):
                continue
            complete = np.diff(v).max() <= 0.51
            b, c = y[i - 30 : i + 31], z[i - 30 : i + 31]
            if min(z[i] / sd, np.sort(c[28:33])[-2] / sd * 2) < 8:
                continue
            near = (b[28:33] > 4 * sig) & (c[28:33] > 4 * sd)
            if near.sum() < 2 or not near[1:4].sum() >= 2:
                continue
            lo, hi = 30, 30
            while lo > 0 and b[lo - 1] > 0.5 * y[i]:
                lo -= 1
            while hi < 60 and b[hi + 1] > 0.5 * y[i]:
                hi += 1

            def center(w):
                return np.nanmedian(w[:15])

            b0 = center(b)
            c0 = center(c)
            amp = (y[i] - b0) / (1 + sign * b0)
            sap = (z[i] - c0) / (1 + sign * c0)
            area = np.trapezoid((b[27:46] - b0) / (1 + sign * b0), v[27:46]) * 60
            record = dict(
                complete=complete,
                tic=tic,
                sector=sector,
                btjd=t[i],
                sign=sign,
                rise=amp,
                sap=sap,
                snr=amp / sig,
                sap_snr=sap / sd,
                n=near.sum(),
                width_bins=hi - lo + 1,
                pre=np.mean(b[24:29] - b0) / sig,
                post=np.mean(b[32:37] - b0) / sig,
                ed=area,
                prior=(abs(before.btjd - t[i]) * 1440 < 6).any(),
            )
            records.append(record)
    return records, dict(
        tic=tic, sector=sector, n=len(V), noise=sig, span_d=t[-1] - t[0]
    )


def run(cache):
    R = pd.read_csv(ROOT / "receipts.csv")
    F = flags()
    events = []
    curves = []
    for file in R.filename:
        if file.endswith(".fits"):
            one_set, count = one(file, cache, F)
            events.extend(one_set)
            curves.append(count)
    A = pd.DataFrame(events)
    A["short"] = (
        (A.width_bins <= 3)
        & (A.snr >= 20)
        & (A.sap_snr >= 20)
        & (A["n"] >= 3)
        & (A.rise >= 0.05)
    )
    A.to_csv(cache / "allflash.csv", index=False, float_format="%.11g")
    B = A.query("short").sort_values("snr", ascending=False)
    B.to_csv(ROOT / "short.csv", index=False, float_format="%.11g")
    Q = pd.DataFrame(curves)
    Q.to_csv(ROOT / "curves.csv", index=False, float_format="%.11g")
    print("points", Q.n.sum(), "files", len(Q), "stars", Q.tic.nunique())
    print(A.groupby(["sign", "short", "prior"]).size())
    print(A[A.complete].groupby(["sign", "short", "prior"]).size())
    print(
        B.round(
            {
                "btjd": 6,
                "rise": 3,
                "sap": 3,
                "pre": 3,
                "post": 3,
                "snr": 1,
                "sap_snr": 1,
                "ed": 2,
            }
        )
        .head(25)
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("cache", type=Path)
    run(p.parse_args().cache)
