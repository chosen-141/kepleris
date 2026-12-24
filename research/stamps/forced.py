"""Fit the spatially varying SDSS psField eigenimage model and same-field controls."""

from sdss import *
from scipy.ndimage import spline_filter
from scipy.spatial import cKDTree
import requests

url = "https://data.sdss.org/sas/dr17/eboss/photo/redux/301/5403/objcs/4/psField-005403-4-0191.fit"


def psfield(b):
    file = root / "psf"
    if not file.exists():
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        file.write_bytes(r.content)
    a = fits.getdata(file, 1 + "ugriz".index(b))
    co = a["c"][:, :3, :3].astype(float)
    images = np.array([row.reshape(51, 51) for row in a["RROWS"]])

    def at(x, y):
        w = co @ (((y + 0.5) * 0.001) ** np.arange(3))
        p = (w @ (((x + 0.5) * 0.001) ** np.arange(3))) @ images.reshape(len(w), -1)
        return (p / p.sum()).reshape(51, 51)

    return at


def catalog(b):
    D, h = fits.getdata(root / f"sdss_{b}.fits", header=True)
    w = WCS(h)
    g = pd.read_csv(root / "6791gaia", dtype={"source_id": str})
    g.ra -= 10.55 * g.pmra.fillna(0) / 3.6e6 / np.cos(np.deg2rad(g.dec))
    g.dec -= 10.55 * g.pmdec.fillna(0) / 3.6e6
    g["x"], g["y"] = w.all_world2pix(g.ra, g.dec, 0)
    p = g[g.source_id == "2051294629893394176"].iloc[0]
    d, j = cKDTree(g[["x", "y"]]).query(g[["x", "y"]], k=2)
    G = g[
        (d[:, 1] > 15)
        & (np.hypot(g.x - p.x, g.y - p.y) < 1150)
        & (g.phot_g_mean_mag.between(16.6, 19.1))
        & (g.x > 15)
        & (g.y > 15)
        & (g.y < 1474)
        & (g.x < 2033)
    ].copy()
    G = G.assign(dist=np.hypot(G.x - p.x, G.y - p.y)).sort_values("dist")
    G = pd.concat(
        [g[g.source_id == p.source_id], G[G.source_id != p.source_id].head(400)]
    )
    T = pd.read_csv("validation.csv").query('label=="6791-42"')
    sky = np.array(
        [
            290.22 + T.east.median() / 3600 / np.cos(np.deg2rad(37.77)),
            37.77 + T.north.median() / 3600,
        ]
    )
    dx, dy = w.all_world2pix([sky], 0)[0] - [p.x, p.y]
    return D, w, G, dx, dy


def photometry(b):
    D, w, G, dx, dy = catalog(b)
    kernel = psfield(b)
    res = []
    Y, X = np.mgrid[-6:7, -6:7]
    for k, r in enumerate(G.itertuples()):
        x, y = round(r.x), round(r.y)
        data = D[y + Y, x + X].astype(float)
        peak = data[4:9, 4:9].max()
        if not np.isfinite(data).all() or peak <= 0:
            continue
        P = kernel(r.x, r.y)
        interp = spline_filter(P)

        def stamp(u, v):
            return map_coordinates(
                interp, [Y + 25 - v, X + 25 - u], order=3, prefilter=False
            )

        def fn(a, shift=False):
            u, v, A, c, sx, sy, B = a[:7]
            h, l = a[7:9] if shift else (dx, dy)
            return (
                A * stamp(u, v) + c + sx * X + sy * Y + B * stamp(u + h, v + l) - data
            )

        fit = least_squares(
            lambda a: fn(a).ravel(),
            [r.x - x, r.y - y, peak / P.max(), 0, 0, 0, 0],
            loss="soft_l1",
            f_scale=0.03 * peak,
            max_nfev=30,
        )
        u, v, A, c, sx, sy, B = fit.x
        res.append([r.source_id, b, A, B, B / A, np.std(fit.fun) / peak, u, v])
        if k == 0:
            # A free-location sensitivity check, only interpreted for positive flux.
            free = least_squares(
                lambda a: fn(a, True).ravel(),
                np.r_[fit.x, dx, dy],
                loss="soft_l1",
                f_scale=0.03 * peak,
                max_nfev=60,
            )
            du, dv = free.x[-2:]
            sky = w.all_pix2world([[x + u + du, y + v + dv]], 0)[0]
            print(
                "target",
                b,
                round(B / A, 4),
                np.round([dx, dy, du, dv], 3),
                np.round(sky, 7),
                flush=True,
            )
            np.savez(
                root / f"map{b}.npz",
                raw=data,
                ref=stamp(u, v) * A,
                resid=-fn([u, v, A, c, sx, sy, 0]),
                du=u + dx,
                dv=v + dy,
                center=[u, v],
            )
            target = [b, dx, dy, A, B, B / A, du, dv, *sky, free.x[6] / free.x[2]]
    return pd.DataFrame(
        res, columns=["source_id", "b", "A", "B", "ratio", "rms", "u", "v"]
    ), target


if __name__ == "__main__":
    allbands = []
    targets = []
    for b in "rizgu":
        frame, record = photometry(b)
        allbands.append(frame)
        targets.append(record)
    R = pd.concat(allbands)
    T = pd.DataFrame(
        targets,
        columns=[
            "band",
            "dx",
            "dy",
            "primary",
            "secondary",
            "ratio",
            "fit_dx",
            "fit_dy",
            "ra",
            "dec",
            "free_ratio",
        ],
    )
    T.to_csv("forced.csv", index=False, float_format="%.8f")
    # Compare identical stars across filters to keep correlations.
    A = (
        R[R.rms < 0.12]
        .pivot(index="source_id", columns="b", values="ratio")
        .dropna(subset=["r", "i", "z"])
    )
    z = A[["r", "i", "z"]]
    med = z.median()
    s = 1.483 * (z - med).abs().median()
    A["red_score"] = ((z - med) / s).mean(1)
    A.to_csv("forced_controls.csv", float_format="%.7f")
    print(
        "rank",
        A.red_score.rank(ascending=False).get("2051294629893394176"),
        len(A),
        A.red_score.nlargest(5),
        flush=True,
    )
