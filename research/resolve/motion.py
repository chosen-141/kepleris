"""Relative motion tests, including alternate centroid choices and field stars."""

from hst import *
from scipy.ndimage import maximum_filter, gaussian_filter


def core(D, Q, xy, s=1.35, mask=False):
    y, x = np.mgrid[-7:8, -7:8].reshape(2, -1)
    xc, yc = np.rint(xy).astype(int).T
    X = xc[:, None] + x
    Y = yc[:, None] + y
    z = D[Y, X].astype(float)
    b = np.median(z, axis=1)
    V = np.maximum(z - b[:, None], 0)
    bad = Q[Y, X] != 0
    if mask:
        V[bad] = 0
    u, v = xy.T
    for i in range(9):
        r2 = (X - u[:, None]) ** 2 + (Y - v[:, None]) ** 2
        w = V * np.exp(-0.5 * r2 / (2.1 if i == 0 else s) ** 2)
        f = w.sum(1)
        u = (X * w).sum(1) / np.maximum(f, 0.001)
        v = (Y * w).sum(1) / np.maximum(f, 0.001)
    return (
        np.stack([u, v], axis=1),
        V.max(1),
        np.sum(bad & (r2 < 4**2), axis=1),
        V.sum(1),
        np.sum(bad & (r2 < 2**2), axis=1),
    )


def project(path):
    F = fits.open(path)
    h = F[4]
    W = WCS(h.header, F)
    D = h.data
    Q = F[6].data
    ph = F[0].header
    mid = ph["EXPSTART"] + ph["EXPTIME"] / 172800
    year = Time(mid, format="mjd").jyear
    g = field()
    sk = shifted(g, year)
    xy = W.all_world2pix(sk / [sx, 3600] + [gx, gy], 0, quiet=True)
    inside = (xy[:, 0] > 9) & (xy[:, 0] < 4086) & (xy[:, 1] > 9) & (xy[:, 1] < 2038)
    xy = xy[inside]
    sk = sk[inside]
    g = g[inside].reset_index(drop=True)
    hh = pd.read_csv("hst.csv").query("frame==@path.stem").iloc[0]
    pred = np.vstack([xy, [hh.x, hh.y]])
    result = []
    for s in [1.0, 1.35, 1.7, 2.0]:
        for mask in (False, True):
            pos, v, nb, tot, nb2 = core(D, Q, pred, s, mask)
            est = (W.all_pix2world(pos, 0) - [gx, gy]) * [sx, 3600]
            H = np.column_stack([np.ones(len(sk)), sk / 100])
            near = (
                (g.phot_g_mean_mag > 16.8)
                & (g.phot_g_mean_mag < 20.5)
                & (g.dist > 3)
                & (v[:-1] > 150)
                & (v[:-1] < 69000)
                & g.pmra.notna()
            )
            use = near.copy()
            for tol in [0.1, 0.06, 0.035, 0.025]:
                beta = np.linalg.lstsq(H[use], (sk - est[:-1])[use], rcond=None)[0]
                resid = sk - (est[:-1] + H @ beta)
                use = near & (np.linalg.norm(resid, axis=1) < tol)
            offset = est[-1] + beta[0]
            local = near & (g.dist < 45) & (np.linalg.norm(resid, axis=1) < 0.05)
            result.append(
                [
                    path.stem,
                    s,
                    mask,
                    nb[-1],
                    nb2[-1],
                    use.sum(),
                    local.sum(),
                    *offset,
                    *(offset + np.median(resid[local], axis=0)),
                    *np.median(abs(resid[local]), axis=0),
                ]
            )
            if s == 1.35 and not mask:
                refs = pd.DataFrame(
                    {
                        "sid": g.source_id,
                        "r": g.dist,
                        "mag": g.phot_g_mean_mag,
                        "pe": g.pmra,
                        "pn": g.pmdec,
                        "de": resid[:, 0],
                        "dn": resid[:, 1],
                        "peak": v[:-1],
                        "rate": tot[:-1] / ph["EXPTIME"],
                    }
                )
                refs = refs[near & (np.linalg.norm(resid, axis=1) < 0.1)]
                # Detect unreferenced stars in the same frame, then crossmatch by position.
                z = gaussian_filter(np.clip(D, 0, 16000), 1.05)
                y, x = np.where((z == maximum_filter(z, 7)) & (z > 170))
                ok = (x > 9) & (x < 4086) & (y > 9) & (y < 2038)
                pp, mv, k, flux, b = core(D, Q, np.column_stack([x[ok], y[ok]]))
                sky = (W.all_pix2world(pp, 0) - [gx, gy]) * [sx, 3600]
                sky += np.column_stack([np.ones(len(sky)), sky / 100]) @ beta
                stars = np.column_stack([sky, flux / ph["EXPTIME"], mv, k])
    F.close()
    A = pd.DataFrame(
        result,
        columns=[
            "frame",
            "width",
            "mask",
            "nflag4",
            "nflag2",
            "nglobal",
            "nlocal",
            "east",
            "north",
            "e_local",
            "n_local",
            "med_e",
            "med_n",
        ],
    )
    return A, refs, stars, year


def main():
    a, r, p, y = project(cache / "jcau96cbq.fits")
    b, s, q, z = project(cache / "jexu15unq.fits")
    c, m, _, _ = project(cache / "jexu15urq.fits")
    pd.concat([a, b, c]).to_csv("centroids.csv", index=False, float_format="%.9g")
    dt = z - y
    v = r.merge(s, on="sid")
    for dist in [120, 50]:
        g = v[(v.r_x < dist) & (v.mag_x > 17.2)]
        err = 1000 * (g[["de_y", "dn_y"]].values - g[["de_x", "dn_x"]].values) / dt
        print(
            "control",
            dist,
            len(g),
            np.percentile(err, [16, 50, 84], axis=0),
            np.percentile(np.linalg.norm(err, axis=1), [50, 95]),
        )
    v.to_csv("gaia_motion.csv", index=False, float_format="%.9g")
    for target in [b, c]:
        e = (
            1000
            * (
                target[["east", "north", "e_local", "n_local"]].values
                - a[["east", "north", "e_local", "n_local"]].values
            )
            / dt
        )
        print(e.round(3))
    print(a.iloc[2], b.iloc[2])
    d, j = cKDTree(q[:, :2]).query(p[:, :2])
    u, k = cKDTree(p[:, :2]).query(q[:, :2])
    match = (
        (d < 0.2)
        & (k[j] == np.arange(len(j)))
        & (abs(np.log(p[:, 2] / q[j, 2])) < 0.35)
        & (p[:, 3] < 70000)
        & (q[j, 3] < 70000)
    )
    P = p[match]
    Q = q[j[match]]
    mu = (Q[:, :2] - P[:, :2]) * 1000 / dt
    near = np.linalg.norm(P[:, :2], axis=1)
    select = (P[:, 2] > 25) & (P[:, 2] < 160) & (near < 100)
    L = pd.DataFrame(
        dict(
            e=P[:, 0],
            n=P[:, 1],
            distance=near,
            rate=P[:, 2],
            rate2=Q[:, 2],
            pm_e=mu[:, 0],
            pm_n=mu[:, 1],
            near_flux=select,
        )
    )
    print("pairs", len(L), sum(select))
    print(L.nsmallest(5, "distance").to_string(index=False))
    print(
        "mode vicinity",
        np.sum(np.linalg.norm(mu - [-0.4, -2.3], axis=1) < 1),
        np.median(mu, axis=0),
    )
    L.to_csv("local_motion.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    main()
