"""Independent two-profile fits on five SDSS frames at a fixed Kepler-predicted displacement."""

from localize import *
from scipy.ndimage import map_coordinates
import hashlib


def fitband(b):
    fn = root / f"sdss_{b}.fits"
    D, h = fits.getdata(fn, header=True)
    w = WCS(h)
    g = pd.read_csv(root / "6791gaia", dtype={"source_id": str})
    g.ra -= 10.55 * g.pmra.fillna(0) / 3.6e6 / np.cos(np.deg2rad(g.dec))
    g.dec -= 10.55 * g.pmdec.fillna(0) / 3.6e6
    g["x"], g["y"] = w.all_world2pix(g.ra, g.dec, 0)
    p = g[g.source_id == "2051294629893394176"].iloc[0]
    d, j = cKDTree(g[["x", "y"]]).query(g[["x", "y"]], k=2)
    G = g[
        (d[:, 1] > 16)
        & (np.hypot(g.x - p.x, g.y - p.y) < 650)
        & (g.phot_g_mean_mag.between(15.6, 19.4))
        & (g.x > 15)
        & (g.y > 15)
    ].copy()
    G = G.assign(dist=np.hypot(G.x - p.x, G.y - p.y)).sort_values("dist")
    G = pd.concat(
        [g[g.source_id == p.source_id], G[G.source_id != p.source_id].head(130)]
    )
    # Position set from five Kepler Fourier centers, relative to the catalog star.
    T = pd.read_csv("validation.csv").query('label=="6791-42"')
    sky = np.array(
        [
            290.22 + T.east.median() / 3600 / np.cos(np.deg2rad(37.77)),
            37.77 + T.north.median() / 3600,
        ]
    )
    dx, dy = w.all_world2pix([sky], 0)[0] - [p.x, p.y]
    print(b, len(G), dx, dy, flush=True)
    base = []
    pix = []

    def moffat(x, y, s, beta, ell, tilt):
        return (
            1 + ((1 + ell) * x * x + (1 - ell) * y * y + 2 * tilt * x * y) / (s * s)
        ) ** (-beta)

    for r in G.itertuples():
        x, y = round(r.x), round(r.y)
        Y, X = np.mgrid[-7:8, -7:8]
        action = D[y + Y, x + X].astype(float)
        val = action[5:10, 5:10].max()
        if not np.isfinite(action).all() or val <= 0:
            continue
        Z = action / val

        def residual(a):
            u, v, amp, s, beta, e, l, c = a
            return (c + amp * moffat(X - u, Y - v, s, beta, e, l) - Z).ravel()

        fit = least_squares(
            residual,
            [r.x - x, r.y - y, 1, 2.5, 3, 0, 0, 0],
            bounds=(
                [-1.7, -1.7, 0.3, 0.9, 1.4, -0.3, -0.3, -0.25],
                [1.7, 1.7, 2, 6, 7, 0.3, 0.3, 0.25],
            ),
            loss="soft_l1",
            f_scale=0.045,
        )
        u, v, A, s, beta, e, l, c = fit.x
        base.append([r.source_id, r.phot_g_mean_mag, val, *fit.x, np.std(fit.fun)])
        pix.append(action)
    frame = pd.DataFrame(
        base,
        columns=[
            "source_id",
            "mag",
            "peak",
            "u",
            "v",
            "amp",
            "scale",
            "beta",
            "ell",
            "tilt",
            "c",
            "rms",
        ],
    )
    z = frame[
        (frame.mag < 18.6) & (frame.rms < 0.08) & (frame.source_id != p.source_id)
    ]
    P = z[["scale", "beta", "ell", "tilt"]].median().values
    res = []
    for k, r in enumerate(frame.itertuples()):
        if k > 0 and (r.rms > 0.12 or abs(r.mag - p.phot_g_mean_mag) > 1.2):
            continue
        Z = pix[k] / r.peak

        def model(a):
            u, v, A, c, sx, sy, B = a
            return (
                c
                + sx * X
                + sy * Y
                + A * moffat(X - u, Y - v, *P)
                + B * moffat(X - u - dx, Y - v - dy, *P)
            )

        def optimize(Z):
            return least_squares(
                lambda a: (model(a) - Z).ravel(),
                [r.u, r.v, r.amp, r.c, 0, 0, 0],
                loss="soft_l1",
                f_scale=0.05,
            )

        fit = optimize(Z)
        u, v, A, c, sx, sy, B = fit.x
        # Compare fixed-location retrieval of a 2% injected secondary to the original fit.
        mod = Z + 0.02 * A * moffat(X - u - dx, Y - v - dy, *P)
        resp = (optimize(mod).x[-1] - B) / A
        res.append([b, r.source_id, r.mag, A * r.peak, B / A, resp, np.std(fit.fun)])
        if k == 0:
            np.savez(
                root / f"res_{b}.npz",
                img=pix[k],
                residual=(Z - model([u, v, A, c, sx, sy, 0])) * r.peak,
                du=u + dx,
                dv=v + dy,
            )
    R = pd.DataFrame(
        res, columns=["band", "source_id", "mag", "peak", "fraction", "response", "rms"]
    )
    ctl = R.iloc[1:]
    median = ctl.fraction.median()
    return R, [
        b,
        len(ctl),
        dx,
        dy,
        R.fraction.iloc[0],
        median,
        1.483 * (ctl.fraction - median).abs().median(),
        int((ctl.fraction >= R.fraction.iloc[0]).sum()),
        ctl.response.median(),
        R.response.iloc[0],
        hashlib.sha256(fn.read_bytes()).hexdigest(),
    ]


if __name__ == "__main__":
    out = []
    data = []
    for b in "grizu":
        d, r = fitband(b)
        out.append(r)
        data.append(d)
        print(r[:-1], flush=True)
    pd.DataFrame(
        out,
        columns=[
            "band",
            "controls",
            "dx",
            "dy",
            "ratio",
            "median",
            "mad_sigma",
            "n_as_large",
            "median_injection_response",
            "target_injection_response",
            "sha256",
        ],
    ).to_csv("sdss.csv", index=False, float_format="%.8f")
    pd.concat(data).to_csv("sdss_controls.csv", index=False, float_format="%.7f")
