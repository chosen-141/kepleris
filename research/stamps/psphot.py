"""Empirical local PSF fit on Pan-STARRS stack and individual images."""

from localize import *
from scipy.ndimage import map_coordinates, shift
from astropy.wcs import FITSFixedWarning
import warnings

warnings.filterwarnings("ignore", category=FITSFixedWarning)


def register(A, X, Y):
    u = np.zeros(len(A))
    v = u.copy()
    H = A - np.median(A[:, X**2 + Y**2 > 100], axis=1)[:, None, None]
    for i in range(7):
        x = X - u[:, None, None]
        y = Y - v[:, None, None]
        w = np.exp(-0.5 * (x * x + y * y) / 2.1**2) * H

        def move(B):
            return (w * B).sum((1, 2)) / w.sum((1, 2))

        u += (1.4 * move(x)).clip(-1, 1)
        v += (1.4 * move(y)).clip(-1, 1)
    return (
        np.array(
            [
                map_coordinates(a, [Y + 13 + dy, X + 13 + dx], order=3)
                for a, dx, dy in zip(H, u, v)
            ]
        ),
        u,
        v,
    )


def lin(A, T, dx, dy, rad=9):
    Y, X = np.mgrid[-13:14, -13:14]
    gy, gx = np.gradient(T)
    core = X * X + Y * Y <= rad**2
    B = np.array([T, gx, gy, np.ones_like(T), X, Y, shift(T, [dy, dx], order=3)])
    C = np.linalg.lstsq(B[:, core].T, A[:, core].T, rcond=None)[0].T
    R = A - (C @ B.reshape(len(C.T), -1)).reshape(A.shape)
    return (
        C[:, -1] / C[:, 0],
        np.std(R[:, core], axis=1) / C[:, 0],
        R + C[:, -1, None, None] * B[-1],
        C,
    )


def analyze(path, g, store=False):
    D, h = fits.getdata(path, header=True)
    w = WCS(h)
    b = h["FPA.FILTER"][0]
    j0 = (h["MJD-OBS"] - 57388) / 365.25
    G = g.copy()
    G["x"], G["y"] = w.all_world2pix(
        g.ra + j0 * g.pmra.fillna(0) / 3.6e6 / np.cos(np.deg2rad(g.dec)),
        g.dec + j0 * g.pmdec.fillna(0) / 3.6e6,
        0,
    )
    P = G.iloc[0]
    dx, dy = w.all_world2pix([[290.217616834, 37.857683969]], 0)[0] - [P.x, P.y]
    G = G[
        (G.x > 14) & (G.x < D.shape[1] - 15) & (G.y > 14) & (G.y < D.shape[0] - 15)
    ].copy()
    Y, X = np.mgrid[-13:14, -13:14]
    A = D[
        G.y.round().astype(int).values[:, None, None] + Y,
        G.x.round().astype(int).values[:, None, None] + X,
    ].astype(float)
    valid = np.all(np.isfinite(A), axis=(1, 2))
    if not valid[0] or valid.sum() < 9:
        return None
    G = G[valid].copy()
    A = A[valid]
    H, u, v = register(A, X, Y)
    peak = np.mean(H[:, X**2 + Y**2 <= 1], axis=1)
    A = H / peak[:, None, None]
    ok = (peak > 0) & (np.hypot(u, v) < 2)
    if not ok[0]:
        return None
    ref = ok & (G.phot_g_mean_mag.values < 18.3)
    ref[0] = False
    if ref.sum() < 6:
        return None
    T = np.median(A[ref], axis=0)
    ratio, rms, R, C = lin(A, T, dx, dy)
    ref &= (rms > 0) & (rms < 0.13)
    if ref.sum() < 5:
        return None
    T = np.median(A[ref], axis=0)
    ratio, rms, R, C = lin(A, T, dx, dy)
    good = (
        ok
        & (rms > 0)
        & (rms < 0.20)
        & (np.abs(G.phot_g_mean_mag.values - 17.866) < 1.35)
    )
    good[0] = False
    if good.sum() < 5:
        return None
    med = np.median(ratio[good])
    sig = 1.483 * np.median(abs(ratio[good] - med))
    # Full width in pixels derived from area above half maximum.
    width = 2 * np.sqrt(np.sum(T > 0.5 * T.max()) / np.pi)
    if store:
        np.savez(root / f"psall{b}.npz", A=A, ref=ref, good=good)
        np.savez(
            root / f"psmap{b}.npz",
            img=A[0],
            T=T,
            residual=R[0],
            dx=dx,
            dy=dy,
            ratio=ratio,
            good=good,
        )
        G = G.assign(ratio=ratio, rms=rms, control=good)
        G[["source_id", "ratio", "rms", "control"]].to_csv(
            root / f"ctrl{b}.csv", index=False
        )
    return dict(
        name=path.stem,
        b=b,
        mjd=h["MJD-OBS"],
        exp=h["EXPTIME"],
        n=good.sum(),
        ref=ref.sum(),
        ratio=ratio[0],
        resid=ratio[0] - med,
        scale=sig,
        rms=rms[0],
        width=width,
        as_large=int((ratio[good] >= ratio[0]).sum()),
        peak=peak[0],
        median=med,
        dx=dx,
        dy=dy,
    )


def refs():
    g = pd.read_csv(root / "6791gaia", dtype={"source_id": str})
    d, j = cKDTree(coords(g.ra, g.dec, "6791")).query(coords(g.ra, g.dec, "6791"), k=2)
    star = g.source_id == "2051294629893394176"
    return pd.concat(
        [g[star], g[~star & (d[:, 1] > 6) & (g.phot_g_mean_mag.between(14.5, 19.4))]]
    )


if __name__ == "__main__":
    G = refs()
    rows = []
    for b in "grizy":
        r = analyze(root / f"ps{b}.fits", G, True)
        print(r, flush=True)
        if r:
            rows.append(r)
    pd.DataFrame(rows).to_csv("ps_stack.csv", float_format="%.8g", index=False)
    for fn in sorted(root.glob("ps?_*.fits")):
        r = analyze(fn, G)
        if r:
            rows.append(r)
    pd.DataFrame(rows[5:]).to_csv("ps_visits.csv", float_format="%.11g", index=False)
