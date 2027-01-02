"""Differential photometry and fixed-epoch recurrence test for LMC-08817."""

from fields import *
from scipy.optimize import least_squares
from astropy.time import Time

target = "OGLE-LMC-ECL-08817"


def event_data(b):
    t, m, e = series(target, "4" + b)
    j = abs(t - 10381.55) < 32
    t, m, e = t[j], m[j], e[j]
    side = abs(t - 10381.55) > 3
    d = catalog()
    d = d[d.field.fillna("").str.startswith("LMC510.10.") & (d.index != target)]
    a = []
    meta = []
    for n in d.index:
        T, M, S = series(n, "4" + b)
        if len(T) < 20:
            continue
        k = match(t, T)
        if sum(k & side) < 6 or sum(k & ~side) < 1:
            continue
        ix = np.searchsorted(T, t).clip(1, len(T) - 1)
        ix -= abs(t - T[ix - 1]) < abs(t - T[ix])
        y = M[ix] - np.median(M[ix[k & side]])
        y[~k] = np.nan
        scatter = np.nanmedian(abs(y[side])) * 1.4826
        if scatter > 0.035:
            continue
        a.append(y)
        meta.append([n, b, d.loc[n].I, scatter, np.nanmedian(y[~side])])
    a = np.array(a)
    cm = np.nanmedian(a, axis=0)
    mm = m - np.median(m[side])
    z = mm - cm
    z -= np.median(z[side])
    out = []
    for day in range(10379, 10384):
        idx = np.floor(t) == day
        if not idx.sum():
            continue
        delta = np.nanmedian(a[:, idx], axis=1)
        out.append(
            [
                b,
                day,
                idx.sum(),
                np.median(mm[idx]),
                np.median(cm[idx]),
                np.median(z[idx]),
                np.isfinite(delta).sum(),
                (delta > 0.04).sum(),
                np.nanpercentile(delta, 90),
            ]
        )
    return t, z, e, out, meta


def profile(t, b, c, flat, s1, s2, depth):
    return b + depth * np.clip(
        np.minimum((t - c + flat) / s1 + 1, (c + flat - t) / s2 + 1), 0, 1
    )


def fit(t, z, e):
    def obj(p):
        return (z - profile(t, *p)) / e

    a = least_squares(
        obj,
        [0, 10381.55, 0.86, 0.22, 0.22, 0.083],
        bounds=(
            [-0.04, 10380.8, 0.01, 0.01, 0.01, 0.02],
            [0.04, 10382.3, 1.3, 1, 1, 0.18],
        ),
        loss="soft_l1",
    )
    return a.x


def recurrence(c):
    r = catalog().loc[target]
    out = []
    for band in ["I", "V"]:
        t, m, s = series(target, "4" + band)
        for k in [1, 2, 3, 5, 10]:
            p = k * r.P
            cycle = np.rint((t - c) / p)
            j = (abs(t - c - cycle * p) < 0.75) & (cycle != 0)
            u = m - np.median(m)
            out.append(
                [
                    band,
                    k,
                    p,
                    j.sum(),
                    len(set(cycle[j])),
                    sum(u[j] > 0.05),
                    max(u[j]) if j.any() else np.nan,
                ]
            )
    pd.DataFrame(
        out, columns="band multiple days n repeats deep maxMagLoss".split()
    ).to_csv("repeat.csv", index=False)


def run():
    t, z, e, rows, meta = event_data("I")
    T, Z, E, b, h = event_data("V")
    pd.DataFrame(
        rows + b,
        columns="band day targetN raw common corrected controls over40 q90".split(),
    ).to_csv("nights.csv", index=False, float_format="%.7g")
    pd.DataFrame(meta + h, columns="comparison band I scatter center".split()).to_csv(
        "comparison.csv", index=False, float_format="%.7g"
    )
    p = fit(t, z, e)
    print("time", Time(2450000 + p[1], format="jd").iso, p)
    j = np.argmin(abs(T - 10382.58))
    print("V, interpolated I", T[j], Z[j], np.interp(T[j], t, z))
    recurrence(p[1])
    rng = np.random.default_rng(41)
    vals = []
    # bootstrap groups of consecutive exposures within each night
    blocks = np.unique(np.floor(t * 12))
    for _ in range(600):
        w = rng.exponential(size=len(blocks))
        u = fit(t, z, e / np.sqrt(w[np.searchsorted(blocks, np.floor(t * 12))]))
        vals.append([*u, 2 * u[2] + u[3] + u[4]])
    a = np.percentile(vals, [2.5, 50, 97.5], axis=0)
    pd.DataFrame(
        np.vstack([np.r_[p, 2 * p[2] + p[3] + p[4]], a]),
        columns="offset center flatHalf ingress egress mag duration".split(),
        index=["fit", "q025", "q50", "q975"],
    ).to_csv("shape.csv")
    print(a)


if __name__ == "__main__":
    run()
