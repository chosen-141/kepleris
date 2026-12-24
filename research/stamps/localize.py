"""Stitch adjacent detector tiles, form complex harmonic images, localize the variable flux."""

from extract import *
from scipy.optimize import least_squares, minimize_scalar
from scipy.spatial import cKDTree
from functools import lru_cache


class Mosaic:
    def __init__(self, field, q):
        self.tiles = {}
        self.field = field
        self.q = q
        xy = []
        signals = []
        for fn in sorted(root.glob(f"kplr*-{stamp[q]}.npz")):
            data = np.load(fn)
            hdr = fits.Header.fromstring(str(data["header"]))
            if (hdr["CRVAL1"] < 293) != (field == "6791"):
                continue
            w = WCS(hdr)
            x0, y0 = int(hdr["CRVAL1P"]), int(hdr["CRVAL2P"])
            i = int(data["info"][0])
            ny, nx = data["med"].shape
            self.tiles[i] = (x0, y0, nx, ny, w, fn)
            p = pd.read_csv(fn.with_suffix(".csv"))
            p.x += x0
            p.y += y0
            signals.append(p)
            xy.append([x0, y0, x0 + nx, y0 + ny])
        if not xy:
            return
        self.peaks = pd.concat(signals)
        x1, y1 = np.max(xy, axis=0)[2:]
        self.idx = np.zeros((y1 + 12, x1 + 12), dtype=int)
        self.med = np.full_like(self.idx, np.nan, dtype=float)
        for i, (x, y, nx, ny, w, fn) in self.tiles.items():
            self.idx[y : y + ny, x : x + nx] = i
            self.med[y : y + ny, x : x + nx] = np.load(fn)["med"]
        self.offset = np.zeros(2)

    def sky(self, x, y):
        i = self.idx[int(round(y)), int(round(x))]
        if i == 0:
            return np.full(2, np.nan)
        x0, y0, _, _, w, _ = self.tiles[i]
        return w.all_pix2world([[x - x0, y - y0]], 0)[0] + self.offset

    def pixel(self, ra, dec):
        for i, (x, y, nx, ny, w, _) in self.tiles.items():
            dx, dy = w.all_world2pix([[ra, dec] - self.offset], 0)[0]
            if -0.5 <= dx < nx - 0.5 and -0.5 <= dy < ny - 0.5:
                return dx + x, dy + y
        return np.nan, np.nan

    @lru_cache(5)
    def data(self, i):
        d = np.load(self.tiles[i][-1])
        return d["j"], d["t"], d["res"]

    def cut(self, x, y, r=4):
        x, y = round(x), round(y)
        yy, xx = np.mgrid[y - r : y + r + 1, x - r : x + r + 1]
        ind = self.idx[yy, xx]
        mats = []
        jj = []
        for i in np.unique(ind[ind > 0]):
            a, b = self.tiles[i][:2]
            j, t, H = self.data(i)
            mask = ind == i
            mats.append((mask, j, t, H[:, yy[mask] - b, xx[mask] - a]))
            jj.append(j)
        J = jj[0]
        for j in jj[1:]:
            J = np.intersect1d(J, j)
        cube = np.zeros((len(J), *xx.shape), dtype="f4")
        for mask, j, t, H in mats:
            k = np.searchsorted(j, J)
            cube[:, mask] = H[k]
            if mask[r, r]:
                T = t[k]
        return T, cube, xx, yy, ind > 0


def coords(ra, dec, field):
    return (
        np.column_stack(
            [
                np.asarray(ra)
                * np.cos(np.deg2rad(37.77 if field == "6791" else 40.187)),
                dec,
            ]
        )
        * 3600
    )


def gaia(field):
    g = pd.read_csv(root / (field + "gaia"), dtype={"source_id": str})
    g["ra"] -= g.pmra.fillna(0) * 6.5 / (3.6e6 * np.cos(np.deg2rad(g.dec)))
    g["dec"] -= g.pmdec.fillna(0) * 6.5 / 3.6e6
    return g


def vsx(field):
    v = (
        pd.read_csv(root / (field + "vsx"), sep="\t", comment="#", dtype=str)
        .iloc[2:]
        .copy()
    )
    v["ra"] = v.RAJ2000.astype(float)
    v["dec"] = v.DEJ2000.astype(float)
    v.Name = v.Name.str.strip()
    v.Type = v.Type.str.strip()
    v.Period = pd.to_numeric(v.Period, errors="coerce")
    return v


def psf(X, Y, D, good):
    # Symmetric core plus flat sky. Return the unexplained L2 fraction.
    X, Y, D = [z[good] for z in [X, Y, D]]
    k = np.argmax(D)
    scale = max(D[k], 1e-8)
    D = D / scale

    def fun(p):
        x, y, width, a, b = p
        return a * np.exp(-0.5 * ((X - x) ** 2 + (Y - y) ** 2) / width**2) + b - D

    m, n = X[k], Y[k]
    fit = least_squares(
        fun,
        [m, n, 0.8, 1, 0],
        bounds=([m - 1.2, n - 1.2, 0.42, 0.3, -0.4], [m + 1.2, n + 1.2, 1.7, 2.3, 0.4]),
        max_nfev=40,
    )
    x, y, width = fit.x[:3]
    return (
        x,
        y,
        width,
        np.linalg.norm(fit.fun) / max(1e-8, np.linalg.norm(D - D.mean())),
    )


def align(M, g):
    F = np.nan_to_num(M.med)
    pts = []
    ys, xs = np.where((F == maximum_filter(F, size=7)) & (F > 750) & (F < 70000))
    for x, y in zip(xs, ys):
        Y, X = np.mgrid[y - 2 : y + 3, x - 2 : x + 3]
        B = M.med[Y, X]
        if not np.isfinite(B).all():
            continue
        u, v, s, e = psf(X, Y, B, np.isfinite(B))
        if e < 0.32:
            pts.append(M.sky(u, v))
    pts = np.array(pts)
    g = g[g.phot_g_mean_mag < 16.5]
    d, j = cKDTree(coords(g.ra, g.dec, M.field)).query(coords(*pts.T, M.field))
    delta = g.iloc[j][["ra", "dec"]].values - pts
    good = d < 2.5
    if good.sum() < 5:
        return [0, 0, 0, 0]
    M.offset = np.median(delta[good], axis=0)
    conv = np.array([3600 * np.cos(np.deg2rad(pts[:, 1].mean())), 3600])
    return [
        good.sum(),
        *(M.offset * conv),
        np.median(np.linalg.norm((delta[good] - M.offset) * conv, axis=1)),
    ]


def refine(t, y, f, window=0.012):
    def power(u):
        return -(abs(np.exp((-2j * np.pi * u) * t) @ y) ** 2)

    freq = np.linspace(f - window, f + window, 19)
    start = freq[np.argmin([power(v) for v in freq])]
    return minimize_scalar(
        power,
        method="bounded",
        bounds=(start - window / 8, start + window / 8),
        options={"xatol": 1e-10},
    ).x


def image(t, A, f, ref):
    phase = np.exp((-2j * np.pi * f) * t)
    z = (2 / len(t)) * (phase @ A.reshape(len(t), -1)).reshape(A.shape[1:])
    rot = phase @ ref
    return (z * np.conj(rot) / max(abs(rot), 1.0e-12)).real


def phot(C, x, y, s=0.92):
    t, A, X, Y, good = C
    W = np.exp(-((X - x) ** 2 + (Y - y) ** 2) / (2 * s**2)) * good
    return (A.reshape(len(t), -1) @ W.ravel()) / np.sum(W**2)


def measure(M, x, y, f, window=0.012):
    C = M.cut(x, y)
    t, A, X, Y, good = C
    ref = phot(C, x, y)
    f = refine(t, ref, f, window)
    D = image(t, A, f, ref)
    u, v, s, e = psf(X, Y, D, good)
    ra, dec = M.sky(u, v)
    yy = phot(C, u, v)
    f = refine(t, yy, f, window / 2)
    amp = abs(2 / len(t) * np.exp((-2j * np.pi * f) * t) @ yy)
    # Local sidebands with a two-resolution-element guard band.
    fs = (
        f
        + np.r_[
            np.linspace(-0.67, -2 / np.ptp(t), 70), np.linspace(2 / np.ptp(t), 0.67, 70)
        ]
    )
    spec = np.abs(np.exp((-2j * np.pi) * np.outer(fs, t)) @ yy) * 2 / len(t)
    z = np.array(
        [
            2 / len(i) * (np.exp(-2j * np.pi * f * t[i]) @ yy[i])
            for i in np.array_split(np.arange(len(t)), 2)
        ]
    )
    return dict(
        x=u,
        y=v,
        f=f,
        amp=amp,
        ra=ra,
        dec=dec,
        width=s,
        shape_error=e,
        contrast=amp / np.median(spec),
        phase_gap=abs(np.angle(z[1] * np.conj(z[0]))) / (2 * np.pi),
        balance=min(abs(z)) / max(abs(z)),
        coverage=good.sum(),
    )


def cross(S, V, field, key, cols):
    d, j = cKDTree(coords(V.ra, V.dec, field)).query(coords(S.ra, S.dec, field))
    S[key + "_arcsec"] = d
    for k in cols:
        S[k] = V.iloc[j][k].to_numpy()


def process(field, q=1):
    M = Mosaic(field, q)
    if not M.tiles:
        return
    results = []
    if field == "6791":
        g = gaia(field)
        print(field, "calibration", align(M, g), flush=True)
    print(field, len(M.peaks), flush=True)
    for p in M.peaks.itertuples():
        entry = measure(M, p.x, p.y, p.f)
        entry.update(tile=p.tile, x0=int(p.x), y0=int(p.y), ratio=p.ratio, f0=p.f)
        results.append(entry)
    S = pd.DataFrame(results).sort_values("amp", ascending=False)
    S.to_csv(root / (field + f"raw{q}.csv"), index=False)
    S = S[np.isfinite(S.ra)].copy()
    if field == "6791":
        cross(
            S,
            g,
            field,
            "g",
            [
                "source_id",
                "phot_g_mean_mag",
                "phot_variable_flag",
                "best_class_name",
                "bp_rp",
            ],
        )
    cross(S, vsx(field), field, "v", ["Name", "Type", "Period"])
    S.to_csv(root / (field + f"sel{q}.csv"), index=False)


if __name__ == "__main__":
    for field in ["6791", "6819"]:
        process(field)
