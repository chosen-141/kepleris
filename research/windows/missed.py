"""Bound repeat visibility even if whole predicted eclipses can be missed."""

from event import *


def visibility(d, h, low=3, high=6000):
    # Coalesce dates before division. Each cycle contributes at most one vote.
    signed = d
    starts = []
    ends = []
    for d in [signed[signed > 0], signed[signed < 0]]:
        if not len(d):
            continue
        d = np.sort(np.abs(d))
        d = d[d > 3]
        edge = np.flatnonzero(np.diff(d) > 2 * h)
        a = d[np.r_[0, edge + 1]] - h
        b = d[np.r_[edge, len(d) - 1]] + h
        for k in range(1, int(max(b) / low) + 1):
            i = np.searchsorted(b, k * low)
            j = np.searchsorted(a, k * high)
            starts.extend(a[i:j] / k)
            ends.extend(b[i:j] / k)
    x = np.r_[starts, ends, low, high]
    y = np.r_[np.ones(len(starts)), -np.ones(len(ends)), 0, 0]
    u, ix = np.unique(x, return_inverse=True)
    v = np.cumsum(np.bincount(ix, weights=y))
    j = (u >= low) & (u < high)
    return u[j], np.roll(u, -1)[j], v[j].astype(int)


def run():
    t, m, s = series(target)
    c = pd.read_csv("shape.csv").iloc[0].center
    out = []
    for cut, err in [(0.045, 0.3), (0.025, 0.01), (0.015, 0.007)]:
        d = t[(m - np.median(m) < cut) & (s <= err)] - c
        d = d[abs(d) > 3]

        for h in [0.75, 0.50, 0.25]:
            x, b, v = visibility(d, h)
            # Off-boundary checks against direct timing, including all cycles.
            for j in np.random.default_rng(120).integers(0, len(x), 100):
                p = (x[j] + b[j]) / 2
                k = np.rint(d / p)
                assert v[j] == len(set(k[abs(d - k * p) < h]))
            for miss in [0, 1, 2, 3, 5, 10]:
                j = np.flatnonzero(v <= miss)[0]
                out.append(
                    [
                        cut,
                        err,
                        h,
                        len(d),
                        miss,
                        x[j],
                        b[j],
                        min(v[(x < 337) & (b > 334)]),
                        min(v[x < 100]),
                        min(v[x < 30]),
                    ]
                )
    a = pd.DataFrame(
        out,
        columns="cut maxErr h n missed first right min334to337 min3to100 min3to30".split(),
    )
    print(a[a.h == 0.75].to_string(index=False))
    a.to_csv("missed.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
