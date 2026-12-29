"""Spatial projections recoverable from SPOC moments without a target-pixel download."""

from pathlib import Path
from astropy.io import fits
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import linprog

R = Path(__file__).resolve().parent
Q = R.parent / "qpp"
A = pd.read_csv(R.parent / "coolstars" / "cohort.csv").set_index("tic").loc[206556679]
P = pd.read_csv(Q / "rotation.csv").iloc[2].period_min
EPOCH = {104: 4183.990554450955, 105: 4222.44111489646}


def files(base, fast):
    for sector, k in [(104, "search"), (105, "check")]:
        for seconds in [20, 120]:
            p = (
                fast / A[k].replace("s_lc", "a_fast-lc")
                if seconds == 20
                else base / A[k]
            )
            yield sector, seconds, p


def read(file, sector):
    with fits.open(file) as h:
        a = h[1].data
        m = h[2].data
        assert np.array_equal((m & 2) > 0, (m & 8) > 0)
        origin = np.array([h[2].header["CRVAL1P"], h[2].header["CRVAL2P"]])
        xy = np.column_stack(np.where(m & 2))[:, ::-1] + origin
        H = np.column_stack(
            [
                a[k]
                for k in [
                    "TIME",
                    "SAP_FLUX",
                    "MOM_CENTR1",
                    "MOM_CENTR2",
                    "POS_CORR1",
                    "POS_CORR2",
                ]
            ]
        )
        G = H[np.isfinite(H).all(1) & (a["QUALITY"] == 0)]
    t = (G[:, 0] - EPOCH[sector]) * 1440
    return t, G[:, 1], G[:, 2:4], G[:, 4:6], xy


def projected(F, xy, cells):
    cols = np.unique(cells[:, 0])
    assert np.array_equal(cols, [853, 854])
    B = F * (xy[:, 0] - cols[0])
    return np.column_stack((F - B, B))


def cycles(t, L):
    phase = (t - 148) / P
    j = np.rint(phase).astype(int)
    k = np.floor((phase - j + 0.5) * 24).astype(int)
    g = pd.DataFrame(dict(j=j, k=k, Y=L)).groupby(["j", "k"]).Y
    f = g.median().unstack()
    n = g.size().unstack()
    f = f[n >= (25 if len(t) > 20000 else 4)].dropna()
    h = (2 / 24) * f @ np.exp(2j * np.pi * (np.arange(24) + 0.5 - 12) / 24)
    return h


def summarize(t, C, seconds):
    output = []
    measure = []
    for key, v in zip(["left", "right", "total"], [C[:, 0], C[:, 1], C.sum(1)]):
        base = np.median(v[(t > -120) & (t < -15)])
        H = cycles(t, v / base - 1)
        control = H.drop([0, 1, 2])
        A, B, D = H.loc[[0, 1, 2]] - control.mean()
        for j, x in enumerate([A, B, D]):
            y = np.real((control - control.mean()) * A.conjugate() / abs(A))
            output.append(
                [
                    seconds,
                    key,
                    base,
                    j,
                    abs(x),
                    np.angle(x / A) * P / (2 * np.pi),
                    abs(x / A),
                    np.real(x * A.conjugate() / abs(A)),
                    y.max(),
                    int(np.sum(y >= np.real(x * A.conjugate() / abs(A)))),
                    len(y),
                    abs(A * D / B**2),
                ]
            )
    for j in range(-12, 109):
        k = abs(t - j * 10) < 5
        if k.any():
            measure.append([seconds, j * 10, k.sum(), *np.median(C[k], axis=0)])
    return output, measure


def support(xy, mu):
    # The linear program is over flux fractions under nonnegative differences.
    # It reports how much light must fall off the brightest possible single pixel.
    D = np.column_stack((np.ones(len(xy)), xy - xy.mean(0)))
    y = np.r_[1, mu - xy.mean(0)]
    res = []
    for row in np.eye(len(xy)):
        f = linprog(-row, A_eq=D.T, b_eq=y, bounds=(0, 1), method="highs")
        if f.success:
            res.append(-f.fun)
    return 1 - max(res) if res else np.nan


def compare(sector, seconds, t, F, xy, pos, cells):
    avg = np.median(xy, axis=0)
    Y = np.column_stack((F, F[:, None] * (xy - avg)))
    windows = (
        [("initial", -2, 5), ("A", 60, 180), ("B", 450, 590), ("C", 820, 960)]
        if sector == 104
        else [
            (
                "peak",
                -0.8 if seconds == 120 else -0.15,
                0.8 if seconds == 120 else 0.15,
            ),
            ("tail", 1, 4.5),
            ("total", -0.5, 4.5),
        ]
    )
    kernel = pd.read_csv(Q / "aperture.csv").query("sector==@sector")
    rows = []
    for start in [120, 240, 360] if sector == 104 else [20, 40, 60]:
        b = (t >= -start) & (t < (-12 if sector == 104 else -4))
        for method in ["mean", "pointing"]:
            X = (
                np.ones((len(t), 1))
                if method == "mean"
                else np.column_stack((np.ones(len(t)), pos))
            )
            ref = X @ np.linalg.lstsq(X[b], Y[b], rcond=None)[0]
            for name, lo, hi in windows:
                g = (t >= lo) & (t < hi)
                if not g.any():
                    continue
                d = (Y - ref)[g].mean(0)
                loc = avg + d[1:] / d[0]
                target = kernel[["modeled_target_x", "modeled_target_y"]].to_numpy()
                nearby = kernel[["modeled_nearby_x", "modeled_nearby_y"]].to_numpy()
                xg = np.linalg.norm(target - loc, axis=1)
                ng = np.linalg.norm(nearby - loc, axis=1)
                left = 854 - loc[0] if sector == 104 else np.nan
                rows.append(
                    [
                        sector,
                        seconds,
                        start,
                        method,
                        name,
                        g.sum(),
                        d[0],
                        *loc,
                        left,
                        1 - left,
                        support(cells, loc),
                        xg.max(),
                        ng.min(),
                    ]
                )
    return rows


def run(base, fast):
    out = []
    profiles = []
    allrows = []
    for s, c, path in files(base, fast):
        t, F, xy, pos, cells = read(path, s)
        if s == 104:
            C = projected(F, xy, cells)
            assert np.allclose(C.sum(1), F)
            rows, profile = summarize(t, C, c)
            out.extend(rows)
            profiles.extend(profile)
        allrows.extend(compare(s, c, t, F, xy, pos, cells))
    d = pd.DataFrame(
        out,
        columns="cadence_s column base cycle amplitude lag_min ratio aligned max_control as_large controls third_factor".split(),
    )
    print(d.round(5).to_string(index=False))
    d.to_csv(R / "columns.csv", index=False, float_format="%.11g")
    pd.DataFrame(profiles, columns="cadence_s min n col853 col854".split()).to_csv(
        R / "profile.csv", index=False, float_format="%.10g"
    )
    v = pd.DataFrame(
        allrows,
        columns="sector cadence_s reference method window n excess x y left right off_brightest target_max neighbor_min".split(),
    )
    print(
        v.groupby(["sector", "cadence_s", "window"])[
            ["off_brightest", "target_max", "neighbor_min"]
        ]
        .agg(["min", "max"])
        .round(4)
        .to_string()
    )
    v.to_csv(R / "constraints.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("base", type=Path)
    p.add_argument("fast", type=Path)
    a = p.parse_args()
    run(a.base, a.fast)
