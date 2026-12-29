"""Dimming injections with full period recovery and known transit exercises."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from acquire import HERE
from analyze import events, process, refine, search, split, stats, step
from audit192 import offset


def criterion(k, kind, target, p, e, h, ppm, train, check, lib):
    # Six ranked dips in the 0.74–40.9 day training search.
    matched = None
    for v in search(train, lib):
        if v[0] != 1:
            break
        pp, ee, hh, _z = refine(train, *v[3:6], 1)
        # Use the circular phase error near the data midpoint and constrain accumulated drift.
        mid = np.rint((800 - e) / p)
        shift = abs(offset(e + mid * p, pp, ee))
        ismatch = abs(pp / p - 1) * 1460 < h and shift < h / 2
        if ismatch:
            matched = (v[1], pp, ee, hh)
            break
    D = matched if matched is not None else (0, p, e, h)
    rank, pp, ee, hh = D
    t, b = [stats(events(f, pp, ee, hh)) for f in (train, check)]
    keep = (
        t[0] >= 12 and b[0] >= 8 and t[3] >= 5 and b[3] >= 3 and t[4] > 0 and b[4] > 0
    )
    return [
        k,
        kind,
        target,
        p,
        e,
        h,
        ppm,
        rank,
        t[0],
        t[3],
        b[0],
        b[3],
        int(keep),
        int(rank > 0 and keep),
    ]


def inject(X, kois, p, e, h, depth):
    # Fractional trapezoid with 10% ingress, averaged across the native exposure.
    Y = X.copy()
    m = abs(offset(X[0], p, e)) < 0.5 * h + 0.5 * step
    dt = offset(X[0, m], p, e)[:, None] + np.linspace(-0.5, 0.5, 17)[None, :] * step
    profile = np.clip((h * 0.5 - abs(dt)) / (0.1 * h), 0, 1).mean(axis=1)
    # Corrected and aperture detections share observations. Simulate undiluted injection in both.
    for j in (1, 2):
        Y[j, m] *= 1 - profile * depth / 1e6
    return split(process(Y, kois))


def group(root, k, kois, mode):
    X = np.load(root / f"{k}.npz")["X"]
    d = kois[(kois.koi_disposition == "CONFIRMED") & kois.koi_period.between(0.8, 40)]
    if mode == "known":
        if d.empty:
            return None
        # Weakest in-band confirmed candidate by published model S/N.
        a = d.sort_values("koi_model_snr").iloc[0]
        p, e, h, y = a.koi_period, a.koi_time0bk, a.koi_duration / 24, a.koi_depth
        S = split(process(X, kois[kois.kepoi_name != a.kepoi_name]))
        return criterion(k, mode, a.kepoi_name, p, e, h, y, *S, root / "opt.so")
    f = kois[kois.koi_disposition != "FALSE POSITIVE"].sort_values("koi_period")
    period = f.koi_period.values
    mid = np.sqrt(period[1:] * period[:-1])
    gap = period[1:] / period[:-1]
    g = (mid > 0.8) & (mid < 40.0)
    if not g.any():
        return None
    j = np.argmax(gap * g)
    p = mid[j]
    rng = np.random.default_rng(9827 + int(k))
    e = 130.0 + rng.uniform() * p
    star = f.iloc[0]
    radius = float(star.koi_srad)
    mass = float(star.koi_smass)
    if not (np.isfinite(radius + mass) and mass > 0 and radius > 0):
        return None
    # Physical scale: 1, 1.5 or 2 Earth radii. Take a chord 87% of the diameter.
    size = float(mode)
    y = (size / (109.076 * radius)) ** 2 * 1e6
    h = min(p * 0.14, 0.87 * 0.07568 * p ** (1 / 3) * radius * mass ** (-1 / 3))
    h = np.clip(h, 2 * step, 14 * step)
    S = inject(X, kois, p, e, h, y)
    return criterion(
        k, mode, f"{period[j]:.5g}/{period[j + 1]:.5g}", p, e, h, y, *S, root / "opt.so"
    )


def bench(root, kinds):
    K = pd.read_csv(root / "koi.csv", low_memory=False)
    count = pd.read_csv(HERE / "counts.csv")
    cols = [
        "kic",
        "kind",
        "target",
        "period",
        "epoch",
        "duration",
        "depth",
        "rank",
        "train_n",
        "train_z",
        "check_n",
        "check_z",
        "local_pass",
        "recovered",
    ]
    for mode in kinds:
        rows = []
        for k in count.kic:
            dest = root / f"{k}.case{mode}"
            if dest.exists():
                d = pd.read_csv(dest, dtype={"kind": str})
            else:
                val = group(root, k, K[K.kepid == k], mode)
                d = pd.DataFrame([] if val is None else [val], columns=cols)
                d.to_csv(dest, index=False)
            if len(d):
                rows.append(d)
            print(mode, k, len(rows), flush=True)
        df = pd.concat(rows)
        print(
            "Result", mode, len(df), sum(df["rank"] > 0), df.recovered.sum(), flush=True
        )
        df.to_csv(HERE / f"bench{mode}.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    bench(Path(sys.argv[1]), sys.argv[2:] or ["known", "1.5", "1", "2"])
