"""Measure the two stars in individual FLC images, referenced to Gaia DR3."""

from series import *
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates

gaia_id = "2051294629893394176"
gx, gy = 290.217274839, 37.857372565
sx = 3600 * np.cos(np.deg2rad(gy))


def field(r=230):
    g = pd.read_csv(cache / "6791gaia", dtype={"source_id": str})
    g["e"] = (g.ra - gx) * sx
    g["n"] = (g.dec - gy) * 3600
    g["dist"] = np.hypot(g.e, g.n)
    return g[g.dist < r].sort_values("dist").reset_index(drop=True)


def shifted(g, year):
    return (
        g[["e", "n"]].values
        + g[["pmra", "pmdec"]].fillna(0).values * (year - 2016) * 0.001
    )


def centroid(D, xy, r=6):
    y, x = np.mgrid[-r : r + 1, -r : r + 1].reshape(2, -1)
    xc, yc = np.rint(xy).astype(int).T
    X = xc[:, None] + x
    Y = yc[:, None] + y
    z = D[Y, X].astype(float)
    b = np.median(z, axis=1)
    z = z - b[:, None]
    V = np.maximum(z, 0)
    u, v = xy.T
    for i in range(6):
        r2 = (X - u[:, None]) ** 2 + (Y - v[:, None]) ** 2
        w = V * np.exp(-0.5 * r2 / (2.1 if i == 0 else 1.35) ** 2)
        f = w.sum(1)
        u = (X * w).sum(1) / f
        v = (Y * w).sum(1) / f
    a = z * (r2 < 4**2)
    flux = a.sum(1)
    return np.stack([u, v], axis=1), flux, V.max(1), b


def measure(path):
    F = fits.open(path)
    h = F[4]
    W = WCS(h.header, F)
    ph = F[0].header
    mid = ph["EXPSTART"] + ph["EXPTIME"] / 172800
    year = Time(mid, format="mjd").jyear
    g = field()
    sk = shifted(g, year)
    xy = W.all_world2pix(sk / [sx, 3600] + [gx, gy], 0, quiet=True)
    keep = (xy[:, 0] > 8) & (xy[:, 0] < 4087) & (xy[:, 1] > 8) & (xy[:, 1] < 2039)
    xy = xy[keep]
    sk = sk[keep]
    g = g[keep].reset_index(drop=True)
    if g.iloc[0].source_id != gaia_id:
        return []
    pos, flux, v, bg = centroid(h.data, xy)
    est = (W.all_pix2world(pos, 0) - [gx, gy]) * [sx, 3600]
    H = np.column_stack([np.ones(len(sk)), sk / 100])
    near = (
        (g.phot_g_mean_mag > 16.8)
        & (g.phot_g_mean_mag < 20.5)
        & (g.dist > 3)
        & (v > 150)
        & (v < 69000)
        & g.pmra.notna()
    )
    use = near.copy()
    for tol in [0.1, 0.06, 0.035, 0.025]:
        beta = np.linalg.lstsq(H[use], (sk - est)[use], rcond=None)[0]
        resid = sk - (est + H @ beta)
        use = near & (np.linalg.norm(resid, axis=1) < tol)
    sep = np.linalg.norm(resid, axis=1)[use]
    print(
        path.name,
        len(g),
        use.sum(),
        beta[0],
        np.median(sep),
        np.quantile(sep, 0.95),
        flush=True,
    )
    pred = np.array([[(ra - gx) * sx, (dec - gy) * 3600]])
    pix = W.all_world2pix((pred - beta[0]) / [sx, 3600] + [gx, gy], 0)
    a, fl, peak, b = centroid(h.data, pix)
    st = (W.all_pix2world(a, 0) - [gx, gy]) * [sx, 3600] + beta[0]
    star = est[0] + beta[0]
    t = ph["EXPTIME"]
    qx, qy = a[0]
    cols, rows = np.meshgrid(
        np.arange(int(qx) - 14, int(qx) + 15), np.arange(int(qy) - 14, int(qy) + 15)
    )
    rad = np.hypot(cols - qx, rows - qy)
    data = h.data[rows, cols].astype(float)
    ann = data[(rad > 7) & (rad < 12)]
    sky = np.median(ann)
    f4 = (data - sky)[rad < 4].sum() / t
    f6 = (data - sky)[rad < 6].sum() / t
    bad = np.bitwise_or.reduce(F[6].data[rows, cols][rad < 4])
    ab = (
        -2.5
        * np.log10(
            f4 * h.header["PHOTFLAM"] * h.header["PHOTPLAM"] ** 2 / 2.99792458e18
        )
        - 48.60
    )
    x, y = st[0]
    coord = x / sx + gx, y / 3600 + gy
    diff = st[0] - sk[0]
    print(
        "at",
        coord,
        "from Gaia at obs",
        diff,
        "measured",
        st[0] - star,
        "peak",
        peak,
        "flux",
        f4,
        f6,
        "ratio",
        f4 * t / flux[0],
        "DQ",
        bad,
        flush=True,
    )
    return [
        dict(
            frame=path.stem,
            pid=ph["PROPOSID"],
            band=ph["FILTER1"] if ph["FILTER1"].startswith("F") else ph["FILTER2"],
            mjd=mid,
            phase=phase(bary(mid, (0, 0, 0))),
            seconds=t,
            nref=use.sum(),
            r_med=np.median(sep),
            r95=np.quantile(sep, 0.95),
            e_prim=star[0],
            n_prim=star[1],
            x=qx,
            y=qy,
            ra=coord[0],
            dec=coord[1],
            east=x,
            north=y,
            e_rel=diff[0],
            n_rel=diff[1],
            relative_sep=np.linalg.norm(diff),
            to_kepler=np.linalg.norm(st - pred),
            rate4=f4,
            rate6=f6,
            ab4=ab,
            dq4=bad,
        )
    ]


if __name__ == "__main__":
    rows = []
    for f in sorted(cache.glob("j*.fits")):
        rows += measure(f)
    pd.DataFrame(rows).to_csv("hst.csv", float_format="%.11g", index=False)
