"""Predict spatially blended eclipse signals from independently phased OGLE neighbours."""

from short import *
from scipy.ndimage import gaussian_filter1d


def templates(t):
    cat = catalog()
    r = cat.loc[target]
    sep = 3600 * np.hypot((cat.ra - r.ra) * np.cos(np.radians(r.dec)), cat.dec - r.dec)
    cols = []
    rows = []
    for name in sep[(sep < 95) & (sep > 0)].sort_values().index:
        a = cat.loc[name]
        if a.P > 24 or a.I > 19 or not np.isfinite(a.P + a.E):
            continue
        T, M, S = series(name)
        j = (T > 9700) & (abs(T - 10046.5) > 2)
        if sum(j) < 300:
            continue
        ph = phi(T[j], a)
        I = M[j] - np.median(M[j])

        def smooth(y):
            return gaussian_filter1d(
                np.histogram(ph, 180, (0, 1), weights=y)[0].astype(float),
                1.15,
                mode="wrap",
            )

        y = smooth(1 - 10 ** (-0.4 * np.clip(I, -0.3, 1))) / np.maximum(
            0.2, smooth(None)
        )
        z = np.interp(phi(t, a), (np.arange(180) + 0.5) / 180, y, period=1)
        if z.std() < 0.002:
            continue
        cols.append(z)
        rows.append([name, sep[name], a.P, a.I])
    return np.array(cols).T, rows


def prepare():
    h = np.load(C / "s64_fine.npz")
    t = h["t"]
    Y = h["Y"].astype(float)
    x, y = h["x"], h["y"]
    R = np.hypot(x, y)
    edge = R > 2.6
    m = Y - np.median(Y[:, edge], axis=1)[:, None]
    good = np.median(abs(m - np.median(m, axis=0)), axis=1)
    j = good < 4 * np.median(good)
    t = t[j]
    m = m[j]
    W, rows = templates(t)
    pc = np.linalg.svd(m[:, edge] - np.median(m[:, edge], axis=0), full_matrices=False)[
        0
    ][:, :4]
    prf = np.exp(-0.5 * (R / 0.77) ** 2)
    prf /= sum(prf)
    return t, m, x, y, pc, prf / (prf @ prf), (R < 1.65).astype(float), W, rows


def clean(t, m, X, pc):
    j = abs(t - 10046.5) > 0.65
    u = (t - t.mean()) / 10
    other = np.column_stack(
        (np.ones(len(t)), u, u * u, np.sin(u * 4), np.cos(u * 4), pc)
    )
    a = np.column_stack((X, other))
    w = np.ones(len(t))
    for _ in range(3):
        beta = np.linalg.lstsq(a[j] * w[j, None], m[j] * w[j, None], rcond=1e-6)[0]
        r = m - a @ beta
        q = np.median(abs(r), axis=1)
        w = np.minimum(1, 2 * np.median(q) / np.maximum(q, 0.01))
    return m - X @ beta[: X.shape[1]], beta[: X.shape[1]]


def run():
    t, m, x, y, pc, w, ap, X, rows = prepare()
    stats = []
    images = []
    for npc in (0, 2, 4):
        for k in [0, 1, X.shape[1]]:
            selcols = (
                [i for i, r in enumerate(rows) if r[0].endswith("08784")]
                if k == 1
                else list(range(k))
            )
            y0, B = clean(t, m, X[:, selcols], pc[:, :npc])
            a = reduce(t, y0, pc[:, :npc], 10046.5)
            j = (t >= 10046.33) & (t < 10046.55)
            v = a[j].mean(0)
            vals = []
            for c in np.arange(10041.5, 10067, 0.25):
                z = t - c
                b = (z >= -0.17) & (z < 0.05)
                if (
                    abs(c - 10046.5) < 1.5
                    or sum(b) < 60
                    or min(sum((z > 0.34) & (z < 1.5)), sum((z < -0.34) & (z > -1.5)))
                    < 190
                ):
                    continue
                sel = abs(z) < 1.5
                u = reduce(t[sel], y0[sel], pc[sel, :npc], c)[b[sel]].mean(0)
                vals.append([u @ w, u @ ap])
            d = np.array(vals)
            stats.append(
                [
                    npc,
                    k,
                    v @ w,
                    v @ ap,
                    x[v.argmax()],
                    y[v.argmax()],
                    len(d),
                    sum(d[:, 0] >= v @ w),
                    sum(d[:, 1] >= v @ ap),
                    np.median(abs(d[:, 0])) * 1.4826,
                ]
            )
            if k == len(rows) and npc == 4:
                for j0, q in enumerate(rows):
                    images.append(
                        [*q, -B[j0] @ w, -B[j0] @ ap, -B[j0] @ w * np.mean(X[j, j0])]
                    )
                # Binned, differential measurements
                z = []
                for v0 in np.arange(-0.5, 0.51, 0.025):
                    i = (t >= 10046.5 + v0) & (t < 10046.525 + v0)
                    if i.any():
                        z.append(
                            [
                                np.mean(t[i]),
                                i.sum(),
                                a[i].mean(0) @ w,
                                a[i].mean(0) @ ap,
                            ]
                        )
                pd.DataFrame(z, columns="time n signal aperture".split()).to_csv(
                    "residual64.csv", index=False, float_format="%.10g"
                )
    pd.DataFrame(
        images, columns="name arcsec period I fitted prfAper projected".split()
    ).to_csv("blend.csv", index=False, float_format="%.7g")
    z = pd.DataFrame(
        stats,
        columns="pc neighbours signal aperture peakX peakY controls asHigh apHigh mad".split(),
    )
    z.to_csv("residual_check.csv", index=False, float_format="%.7g")
    print(z.round(2).to_string(index=False))


if __name__ == "__main__":
    run()
