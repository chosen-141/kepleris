"""Exploratory turning-point fits, reselecting a knot within training years."""

from validate import *


def solve(t, p, f, s, r, mode):
    h = [r.ph1, r.ph2, r.width, r.width2]
    x, d = basis(p, t, h)
    u = (t - 7800) / 4500
    b = x[:, 5:7].sum(1)
    X = np.column_stack((x, x[:, 1:5] * u[:, None], u * u, b * u))
    fits = []
    for knot in np.arange(6000, 9800, 150) if mode else [0]:
        K = np.column_stack((X, b * np.maximum(0, (t - knot) / 4500))) if mode else X
        w = np.ones(len(f))
        for _ in range(3):
            z = np.linalg.lstsq(w[:, None] * K, f * w, rcond=1e-6)[0]
            res = f - K @ z
            w = np.minimum(
                1,
                3
                * max(0.004, np.median(s), np.median(abs(res)) * 1.48)
                / np.maximum(abs(res), 1e-8),
            )
        fits.append((np.minimum(res * res, 0.08**2).sum(), knot, z))
    return min(fits, key=lambda e: e[0])


def predict(t, p, r, k, z):
    h = [r.ph1, r.ph2, r.width, r.width2]
    x, d = basis(p, t, h)
    u = (t - 7800) / 4500
    b = x[:, 5:7].sum(1)
    X = np.column_stack((x, x[:, 1:5] * u[:, None], u * u, b * u))
    if k:
        X = np.column_stack((X, b * np.maximum(0, (t - k) / 4500)))
    return X @ z


if __name__ == "__main__":
    rows = []
    for r in pd.read_csv("targets.csv").itertuples(index=False):
        if r.name[-5:] not in [
            "01166",
            "32192",
            "38075",
            "29543",
            "18295",
            "30421",
            "03096",
            "32605",
            "35747",
            "17863",
            "06409",
        ]:
            continue
        t, p, f, s = phot(info(r), "4I")
        yr = np.floor((t - 5100) / 365.25)
        for y in [-999, *np.unique(yr)]:
            j = yr != y
            l = []
            for mode in [False, True]:
                _, k, z = solve(t[j], p[j], f[j], s[j], r, mode)
                u = ~j if y != -999 else j
                pred = predict(t[u], p[u], r, k, z)
                l.append(np.minimum((f[u] - pred) ** 2, 0.08**2).sum())
            rows.append(
                [r.name, y, k, 365.25 * z[-2] / 4500, 365.25 * z[-2:].sum() / 4500, *l]
            )
    d = pd.DataFrame(rows, columns="name omitted knot pre post straight broken".split())
    d.to_csv("breaks.csv", index=False, float_format="%.7g")
    print(d[d.omitted == -999])
    a = d[d.omitted != -999].groupby("name").sum()
    print(1 - a.broken / a.straight)
