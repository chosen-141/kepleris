"""Compare at matched phases across epochs. No V data."""

from inspect_data import *


def cells(p, f):
    b = np.floor((p % 1) * 100).astype(int) % 100
    y = np.clip(f, 0.15, 1.12)

    def S(w):
        return np.bincount(b, w, minlength=100)

    n = S(None)
    m = S(y) / np.maximum(n, 1)
    return n, m, np.maximum(S(y * y) - n * m * m, 0)


def compare(x, y, a, c, sigma):
    n, m, r = x
    k, l, s = y
    u = dist(np.arange(0.005, 1, 0.01), a)
    v = dist(np.arange(0.005, 1, 0.01), c)
    w = n * k / np.maximum(n + k, 1)
    d = l - m
    out = []
    for mask in [(u > 0.15) & (v > 0.15), u < 0.065, v < 0.065]:
        z = w * mask
        if z.sum() < 6 or (z > 0).sum() < 5:
            return [np.nan] * 8
        avg = z @ d / z.sum()
        var = max(
            sigma**2,
            z @ ((d - avg) ** 2) / max((z > 0).sum() - 1, 1),
            ((r + s) @ mask) / max(((n + k) @ mask) - 2 * mask.sum(), 1),
        )
        out.extend([avg, var / z.sum()])
    b, B, p, P, h, H = out
    t = b - p
    q = b - h
    Z = t / np.sqrt(B + P)
    W = q / np.sqrt(B + H)
    return [b, t, q, Z, W, np.sign(Z * W) * min(abs(Z), abs(W)), np.sqrt(B), w.sum()]


def run():
    d = sample()
    rows = []
    for r in d[d.P < 12].itertuples():
        t, p, f, s = phot(r, "4I")
        a, b, c = [cells(p[j], f[j]) for j in np.array_split(np.arange(len(t)), 3)]
        sig = max(0.004, np.median(s))
        for label, left, right in [("13", a, c), ("12", a, b), ("23", b, c)]:
            rows.append([r.Index, label, *compare(left, right, r.a, r.c, sig)])
    z = pd.DataFrame(rows, columns="name pair db dp ds zp zs score eb neff".split())
    z.sort_values("score", ascending=False).drop_duplicates("name").to_csv(
        C / "matched.csv", index=False
    )


if __name__ == "__main__":
    run()
