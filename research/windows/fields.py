"""Reconstruct expected exposure times from nearby stars on the same OGLE-IV chip."""

from census import *
from scipy.stats import fisher_exact
from scipy.ndimage import gaussian_filter1d


def match(u, t, tol=0.00045):
    if not len(t):
        return np.zeros(len(u), bool)
    i = np.searchsorted(t, u)
    return np.minimum(abs(t[np.minimum(i, len(t) - 1)] - u), abs(t[i - 1] - u)) <= tol


def witness(n, band="I"):
    m = catalog()
    r = m.loc[n]
    f = r.field.rsplit(".", 1)[0]
    names = m.index[(m.field.str.startswith(f + ".")) & (m.index != n)]

    def cost(k):
        a = m.loc[k]
        return abs(a.I - r.I) * 0.2 + np.hypot((a.ra - r.ra) * 0.36, a.dec - r.dec)

    names = sorted(names, key=cost)[:24]
    obs = [series(k, "4" + band)[0] for k in names]
    if len(obs) < 4:
        return np.array([]), len(obs)
    # Group exposures split by > 70 s. Same-chip differential heliocentric correction is small.
    all_t = np.sort(np.concatenate(obs))
    if not len(all_t):
        return np.array([]), len(obs)
    idx = np.r_[0, np.flatnonzero(np.diff(all_t) > 0.00081) + 1]
    u = np.add.reduceat(all_t, idx) / np.diff(np.r_[idx, len(all_t)])
    ok = np.sum([match(u, t) for t in obs], axis=0) >= max(4, len(obs) * 0.5)
    return u[ok], len(obs)


def sub(t, k):
    return (t >= edges[k]) & (t < edges[k + 1])


def phi(t, r):
    return ((t - r.E) / r.P) % 1


def dist(p, c):
    return abs((p - c + 0.5) % 1 - 0.5)


def template(r, t, f):
    a = sub(t, r.on)
    p = phi(t[a], r)
    d = np.median(f[a]) - f[a]
    low = d > r.cut
    hist = np.histogram(p[low], 200, (0, 1))[0]
    sm = gaussian_filter1d(hist.astype(float), 2.0, mode="wrap")
    axis = np.arange(200) / 200 + 0.0025
    c = axis[sm.argmax()]
    e = axis[(sm * (dist(axis, c) > 0.18)).argmax()]
    j = dist(p, c) < dist(p, e)
    w = []
    for k, b in [(j, c), (~j, e)]:
        x = dist(p[low & k], b)
        w.append(max(0.005, min(0.11, np.percentile(x, 85))) if len(x) >= 4 else 0)
    return c, e, *w


def inside(p, h):
    c, e, w, v = h
    return (dist(p, c) < w) | (dist(p, e) < v)


def audit(r):
    t, m, s = prep(r.name)
    f = 10 ** (-0.4 * (m - np.median(m)))
    h = template(r, t, f)
    i = sub(t, r.on)
    o = sub(t, r.off)
    mask = inside(phi(t, r), h)
    y = np.median(f[i]) - f
    deep = i & (y > r.cut)
    nin = (i & mask).sum()
    hits = (deep & mask).sum()
    nights = len(set(np.floor(t[deep & mask])))
    retained = (o & mask).sum()
    noct = len(set(np.floor(t[o & mask])))
    cycles = len(set(np.floor((t[deep & mask] - r.E) / r.P + 0.25)))
    out = [
        r.name,
        *h,
        hits,
        nin,
        hits / max(1, nin),
        hits / max(1, deep.sum()),
        nights,
        cycles,
        retained,
        noct,
    ]
    if r.off == 0 or (hits < 5 or nights < 4):
        return out + [np.nan] * 8
    a, k = witness(r.name)
    a = a[sub(a, r.off)]
    keep = match(a, t[o])
    expected = inside(phi(a, r), h)
    n = expected.sum()
    b = len(a) - n
    u = (keep & expected).sum()
    v = (keep & ~expected).sum()
    p = fisher_exact([[u, n - u], [v, b - v]], alternative="less").pvalue
    return out + [k, n, u, u / max(n, 1), b, v, v / max(b, 1), p]


if __name__ == "__main__":
    d = pd.read_csv("leads.csv")
    catalog()
    [get(k) for k in ("lmc_4", "smc_4", "lmc_3", "smc_3")]
    with Pool(3) as pool:
        from types import SimpleNamespace

        z = list(
            pool.imap(
                audit, [SimpleNamespace(**x) for x in d.to_dict("records")], chunksize=4
            )
        )
    a = pd.DataFrame(
        z,
        columns="name c1 c2 w1 w2 hits possible purity completeness nights cycles retained noct controls nIn seenIn fracIn nOut seenOut fracOut pMissing".split(),
    )
    a.to_csv("fields.csv", index=False, float_format="%.8g")
