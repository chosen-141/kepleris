"""Exact union of forbidden recurrence intervals for an assumed flat core."""

from event import *


def allowed(dates, c0, c1, half, pmin=3, pmax=6000):
    # Require that all possible centres in [c0,c1] predict a deep observation.
    # Conservative because different dates may rule out different centres.
    lo = np.minimum(abs(dates - c0), abs(dates - c1))
    hi = np.maximum(abs(dates - c0), abs(dates - c1))
    ok = (lo > 3) & ((dates < c0) | (dates > c1))
    a = hi[ok] - half
    b = lo[ok] + half
    assert np.all(a < b)
    # Sweep one cycle number at a time and coalesce overlapping exclusions.
    spans = []
    ix = np.argsort(a)
    a = a[ix]
    b = b[ix]
    for k in range(1, int(b.max() / pmin) + 1):
        start = np.searchsorted(b, k * pmin)
        end = np.searchsorted(a, k * pmax)
        x = a[start:end] / k
        y = b[start:end] / k
        if not len(x):
            continue
        j = np.flatnonzero(x[1:] > y[:-1] + 1e-12)
        spans.extend(zip(x[np.r_[0, j + 1]], y[np.r_[j, len(y) - 1]]))
    free = []
    u = pmin
    for x, y in sorted(spans):
        if x > u:
            free.append((u, x))
        u = max(u, y)
    if u < pmax:
        free.append((u, pmax))
    return free


if __name__ == "__main__":
    c = pd.read_csv("shape.csv").iloc[0].center
    out = []
    for band in ["4I", "3+4I"]:
        t, m, s = prep(target)
        if band == "4I":
            m = m[t > 5100]
            t = t[t > 5100]
        low = np.where(
            t < 5100,
            np.median(m[t < 5100]) if min(t) < 5100 else 0,
            np.median(m[t > 5100]),
        )
        q = t[(m - low < 0.045) & (abs(t - c) > 3)]
        for a, h in [(0, 0.75), (0.10, 0.60), (0.20, 0.45)]:
            free = allowed(q, c - a, c + a, h)
            print(band, a, h, len(free), free[:3])
            for x, y in free:
                out.append([band, a, h, len(q), x, y])
    pd.DataFrame(out, columns="band centerError halfCore n lower upper".split()).to_csv(
        "allowed.csv", index=False
    )
