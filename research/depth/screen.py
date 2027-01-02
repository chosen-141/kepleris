"""Flux-deficit screening. Run in research/depth."""

import sys

sys.path.insert(0, "../magellanic")
from common import *
from scipy.ndimage import gaussian_filter1d


def phot(r, band):
    t, y, s = series(getattr(r, "Index", None) or r.name, band)
    if not len(t):
        return t, t, y, s
    f = 10 ** (-0.4 * (y - np.median(y)))
    return t, ((t - r.E) / r.P + 0.5) % 1 - 0.5, f, s * f * 0.921


def locate(p, f):
    b = ((p % 1) * 100).astype(int) % 100

    def sm(x):
        return gaussian_filter1d(np.bincount(b, x, minlength=100), 1.5, mode="wrap")

    v = sm(np.clip(f, 0.18, 1.04)) / np.maximum(sm(np.ones(len(f))), 1e-5)
    a = np.argmin(np.roll(v, 6)[:13]) - 6
    c = np.argmin(v[23:78]) + 23
    return a * 0.01 + 0.005, c * 0.01 + 0.005


def dist(p, a):
    return abs((p - a + 0.5) % 1 - 0.5)


def stat(t, p, f, a, c):
    u = dist(p, a)
    v = dist(p, c)
    o = (u > 0.15) & (v > 0.15)
    if o.sum() < 30:
        return
    base = np.median(f[o])
    noise = max(0.004, 1.48 * np.median(abs(f[o] - base)))
    out = [base, noise]
    for d in (u, v):
        h = f[d < 0.06]
        if len(h) < 15:
            return
        h = np.clip(h, 0.1, base + 4 * noise)
        out.extend(
            [
                base - h.mean(),
                np.hypot(h.std() / np.sqrt(len(h)), 1.3 * noise / np.sqrt(o.sum())),
            ]
        )
    return out


def run():
    rows = []
    for r in catalog().reset_index().itertuples():
        if "-ECL-" not in r.name:
            continue
        t, y, s = series(r.name)
        if len(t) < 450 or not np.isfinite(r.E + r.P):
            continue
        p = ((t - r.E) / r.P + 0.5) % 1 - 0.5
        f = 10 ** (-0.4 * (y - np.median(y)))
        a, c = locate(p, f)
        i = int(0.4 * len(t))
        if t[-i] - t[i] < 100:
            continue
        b = stat(t[:i], p[:i], f[:i], a, c)
        e = stat(t[-i:], p[-i:], f[-i:], a, c)
        if b is None or e is None:
            continue
        z, w = [(e[j] - b[j]) / np.hypot(b[j + 1], e[j + 1]) for j in (2, 4)]
        rows.append(
            [r.name, len(t), a, c, *b, *e, z, w, min(abs(z), abs(w)) * np.sign(z * w)]
        )
    d = pd.DataFrame(
        rows,
        columns="name n a c b0 noise0 p0 sp0 s0 ss0 b1 noise1 p1 sp1 s1 ss1 z w rank".split(),
    )
    d.sort_values("rank", ascending=False).to_csv(C / "depth.csv", index=False)


if __name__ == "__main__":
    run()
