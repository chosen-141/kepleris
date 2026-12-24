"""Fit a plate solution in physical CCD coordinates, independently checking each channel."""

from localize import *
from functools import cached_property


def plate(x, y):
    # Polynomial and intra-pixel phase terms.
    a = (x - 100) / 100
    b = (y - 800) / 100
    return np.column_stack(
        [
            np.ones_like(a),
            a,
            b,
            a**2,
            b**2,
            a * b,
            np.sin(2 * np.pi * x),
            np.sin(2 * np.pi * y),
            np.cos(2 * np.pi * x),
            np.cos(2 * np.pi * y),
        ]
    )


def sky_to_xy(ra, dec):
    return np.column_stack(
        [
            (np.asarray(ra) - 290.22) * 3600 * np.cos(np.deg2rad(37.77)),
            (np.asarray(dec) - 37.77) * 3600,
        ]
    )


def xy_to_sky(z):
    return z / np.array([3600 * np.cos(np.deg2rad(37.77)), 3600]) + [290.22, 37.77]


def fit(x, y, z):
    B = plate(x, y)
    w = np.ones(len(B))
    for _ in range(8):
        beta = np.linalg.lstsq(w[:, None] * B, w[:, None] * z, rcond=1e-9)[0]
        d = np.linalg.norm(B @ beta - z, axis=1)
        w = 1 / np.sqrt(1 + (d / 0.25) ** 2)
    return beta


def calibrate(M, g):
    f = root / f"cal{M.q}.csv"
    if not f.exists():
        align(M, g)
        F = np.nan_to_num(M.med)
        ys, xs = np.where((F == maximum_filter(F, size=5)) & (F > 400) & (F < 65000))
        pts = []
        for x, y in zip(xs, ys):
            Y, X = np.mgrid[y - 2 : y + 3, x - 2 : x + 3]
            B = M.med[Y, X]
            if not np.isfinite(B).all():
                continue
            u, v, s, e = psf(X, Y, B, np.isfinite(B))
            if e < 0.36:
                pts.append([u, v, s, e, *M.sky(u, v)])
        R = pd.DataFrame(pts, columns=["x", "y", "width", "error", "ra", "dec"])
        G = g[g.phot_g_mean_mag < 17.0]
        d, j = cKDTree(sky_to_xy(G.ra, G.dec)).query(sky_to_xy(R.ra, R.dec), k=2)
        W = G.iloc[j[:, 0]]
        R["g_ra"] = W.ra.values
        R["g_dec"] = W.dec.values
        R["gaia"] = W.source_id.values
        R["g_mag"] = W.phot_g_mean_mag.values
        R["d"] = d[:, 0]
        R["d2"] = d[:, 1]
        R.to_csv(f, index=False)
    R = pd.read_csv(f)
    T = R[(R.d < 2.5) & (R.d2 > 5) & (R.error < 0.30)].copy()
    x, y = T.x.to_numpy(), T.y.to_numpy()
    z = sky_to_xy(T.g_ra, T.g_dec)
    if len(T) < 26:
        raise ValueError(len(T))
    ii = np.arange(len(T)) % 5
    pred = z.copy()
    for k in range(5):
        b = fit(x[ii != k], y[ii != k], z[ii != k])
        pred[ii == k] = plate(x[ii == k], y[ii == k]) @ b
    T["cv_e"], T["cv_n"] = (pred - z).T
    err = np.linalg.norm(pred - z, axis=1)
    per = np.percentile(err, [50, 68, 90, 95])
    print("plate", M.q, len(T), per, flush=True)
    T.to_csv(root / f"calcheck{M.q}.csv", index=False)
    return fit(x, y, z), [M.q, len(T), *per]


def central(M, beta, ra, dec):
    z = sky_to_xy(ra, dec)[0]
    x, y = M.pixel(ra, dec)
    if not np.isfinite(x):
        return x, y
    sol = least_squares(lambda u: (plate(*u) @ beta)[0] - z, [x, y])
    x, y = sol.x
    if M.idx[round(y), round(x)] == 0:
        return np.nan, np.nan
    return x, y


def getM(q):
    M = Mosaic("6791", q)
    g = gaia("6791")
    b, report = calibrate(M, g)
    M.offset = np.zeros(2)
    return M, b, report


def fixed(M, x, y, f, beta):
    C = M.cut(x, y)
    t, A, X, Y, good = C
    LC = phot(C, x, y)
    Z = image(t, A, f, LC)
    u, v, w, e = psf(X, Y, Z, good)
    ra, dec = xy_to_sky((plate(u, v) @ beta)[0])
    return dict(
        x=u, y=v, f=f, ra=ra, dec=dec, width=w, shape_error=e, coverage=int(good.sum())
    )


def go():
    g = gaia("6791")
    S = pd.read_csv(root / "6791freeze.csv")
    reports = []
    rows = []
    for q in [1, 2, 3, 4, 13]:
        M, beta, report = getM(q)
        reports.append(report)
        for p in S.itertuples():
            if q == 1:
                x, y = p.x, p.y
            else:
                x, y = central(M, beta, p.ra, p.dec)
            if not np.isfinite(x):
                continue
            r = measure(M, x, y, p.f, window=0.012)
            H = fixed(M, x, y, r["f"], beta)
            H.update(
                label=p.label,
                q=q,
                df=r["f"] - p.f,
                contrast=r["contrast"],
                amp=r["amp"],
                phase_gap=r["phase_gap"],
                balance=r["balance"],
            )
            rows.append(H)
        M.data.cache_clear()
    pd.DataFrame(
        reports, columns=["q", "calibrators", "cv50", "cv68", "cv90", "cv95"]
    ).to_csv("plate.csv", index=False, float_format="%.5f")
    R = pd.DataFrame(rows)
    cross(R, g, "6791", "g", ["source_id", "phot_g_mean_mag"])
    R.to_csv("positions.csv", index=False, float_format="%.9f")


if __name__ == "__main__":
    go()
