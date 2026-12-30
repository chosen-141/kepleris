"""Fixed-location image fits for Q4. Compare the measured flux deficit with the target and reported neighbours."""

from get import *
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from scan import DT
import json
from edge import veto, K

star = 6521045
T = 389.319
H = 0.591


def refs(w):
    d = json.loads((CACHE / "exofop").read_text())
    coord = d["coordinates"]
    ra, dec = float(coord["ra"]), float(coord["dec"])
    X, Y = w.all_world2pix(ra, dec, 0)
    ans = []
    for c in d["stellar_companions"]:
        a, b = float(c["sep"]), np.deg2rad(float(c["pa"]))
        x, y = w.all_world2pix(
            ra + np.sin(b) * a / 3600 / np.cos(np.deg2rad(dec)),
            dec + np.cos(b) * a / 3600,
            0,
        )
        dm = float(c["dmag"])
        ans.append(
            [
                "AO" + c["scnotes"][0],
                a,
                x - X,
                y - Y,
                c["filt"],
                dm,
                1e6 / (1 + 10 ** (0.4 * dm)),
            ]
        )
    g = pd.read_csv(CACHE / "gaia")
    b = g.loc[g.phot_g_mean_mag.idxmin()]
    for c in g.itertuples():
        x, y = w.all_world2pix(c.ra, c.dec, 0)
        dist = 3600 * np.hypot((c.ra - ra) * np.cos(np.deg2rad(dec)), c.dec - dec)
        dm = c.phot_g_mean_mag - b.phot_g_mean_mag
        if dist < 1:
            continue
        ans.append(
            [
                str(c.source_id),
                dist,
                x - X,
                y - Y,
                "G",
                dm,
                1e6 / (1 + 10 ** (0.4 * dm)),
            ]
        )
    a = pd.DataFrame(
        ans, columns="label arcsec dx dy band delta_mag full_eclipse_ppm".split()
    ).sort_values("arcsec")
    a.to_csv("neighbours.csv", index=False, float_format="%.8g")
    return [(r.label, r.dx, r.dy) for r in a.iloc[:5].itertuples()]


def prepare():
    p = []
    with fits.open(CACHE / "prf.fits") as h:
        for d in h[1:]:
            # Uniform angular sampling in pixels, stored as [row, column].
            r = np.hypot(d.header["CRVAL1P"] - 280, d.header["CRVAL2P"] - 658)
            p.append([1 / r**2, d.data.copy()])
    return sum(i * j for i, j in p) / sum(i for i, j in p)


def profile(t, e, h, d, frac):
    # Three sub-exposure points suffice for a localization template.
    u = abs((t[:, None] - e + d * np.array([-0.333, 0.0, 0.333])) / h)
    return np.clip((0.5 * (1 + frac) - u) / frac, 0, 1).mean(axis=1)


def analyze(f):
    with fits.open(CACHE / f) as h:
        d = h[1].data
        aper = (h[2].data & 2) > 0
        aux = refs(WCS(h[2].header, naxis=2))
        p = d["FLUX"].astype(float)
        t = d["TIME"].astype(float)
        g = (d["QUALITY"] & ~8320) == 0
        pt = np.column_stack([d[x] for x in ["POS_CORR1", "POS_CORR2"]])
        dt = DT if "spix" not in f else DT / 30
        keep = (
            np.isfinite(p[:, aper]).all(axis=1)
            & g
            & np.isfinite(t + pt.sum(axis=1))
            & (abs(pt).max(axis=1) < 0.25)
        )
        t, p, pt = t[keep], p[keep], pt[keep]
    mask = veto(t)
    mean = np.nan_to_num(np.median(np.nan_to_num(p[abs(t - T) < 0.91]), axis=0))
    chosen = mean > 250
    y, x = np.where(chosen)
    q = aper[chosen]
    A = mean[chosen]
    F = A[q].sum()
    p = p[:, chosen]
    valid = np.isfinite(p).all(axis=1)
    t, p, pt, mask = t[valid], p[valid], pt[valid], mask[valid]
    prf = prepare()

    def pr(a, b, x=x, y=y, q=q):
        v = map_coordinates(
            prf,
            [274.5 + 50 * (y - b), 274.5 + 50 * (x - a)],
            order=1,
            mode="constant",
            cval=0.0,
        ).astype(float)
        return v / max(1e-10, v[q].sum())

    loc = least_squares(
        lambda z: (pr(*z) * F - A) / np.sqrt(A), [4.0, 2.4], diff_step=1e-5
    ).x
    # Collapse the charge-bleed column inside the aperture for all model and data fits.
    ix = (x == 4) & q

    def collapse(w):
        return np.concatenate(
            [w[..., ~ix], w[..., ix].sum(axis=-1, keepdims=True)], axis=-1
        )

    pr0 = pr

    def pr(a, b):
        return collapse(pr0(a, b))

    x = np.r_[x[~ix], 4]
    y = np.r_[y[~ix], -1]
    q = np.r_[q[~ix], True]
    A = collapse(A)
    p = collapse(p)
    B = pr(*loc)
    M = A / F
    print(f, "n", len(t), len(A), loc, "PRF residual", np.abs(B - M).sum())

    def calc(e, H, span, correct, other=False):
        l, r = np.searchsorted(t, [e - span, e + span])
        i = np.arange(l, r)
        if not other:
            i = i[mask[i]]
        if len(i) < span * 1.2 / dt:
            return
        phase = t[i] - e
        b = profile(t[i], e, H, dt, 0.018 if not other else 0.045)
        if b.sum() < 0.82 * H / dt:
            return
        D = np.column_stack([np.ones(len(i)), phase, phase**2])
        if correct:
            D = np.column_stack([D, pt[i]])
        u = b - D @ np.linalg.lstsq(D, b, rcond=None)[0]
        if u @ u < b.sum() * 0.09:
            return
        return -(u @ (p[i] - A)) / (u @ u) * 1e6 / F

    def measure(event, h, span, cor, other=False):
        total = calc(event, h, span, cor, other)
        if total is None:
            return
        tests = []
        for e in np.arange(t.min() + span, t.max() - span, 0.12):
            if abs(e - T) < span + 0.35:
                continue
            a = calc(e, h, span, cor)
            if a is not None:
                tests.append(a)
        if len(tests) < 16:
            return
        tests = np.asarray(tests)
        # Regularize empirical noise covariance with a diagonal component.
        v = np.cov(tests.T)
        C = np.linalg.inv(0.8 * v + 0.2 * np.diag(v.diagonal()))
        G = np.column_stack(
            [
                M,
                (pr(*(loc + [0.02, 0])) - pr(*(loc - [0.02, 0]))) / 0.04,
                (pr(*(loc + [0, 0.02])) - pr(*(loc - [0, 0.02]))) / 0.04,
            ]
        )
        op = np.linalg.solve(G.T @ C @ G, G.T @ C)
        z = op @ total
        sig = np.std(tests @ op.T, axis=0)

        def model(a):
            dep = a @ C @ total / (a @ C @ a)
            r = total - a * dep
            return dep, r @ C @ r

        center, r0 = model(M)
        off = []
        for name, dx, dy in aux[:2]:
            alt = pr(*(loc + [dx, dy]))
            off.append(model(alt)[1] - r0)
        sn = np.abs(total) * np.sqrt(np.diag(C))
        print(
            "model",
            round(event, 3),
            span,
            cor,
            "total",
            round(total[q].sum()),
            "profile",
            z.round(1),
            "sigma",
            sig.round(1),
            "chi",
            round(r0, 2),
            "dChi",
            np.round(off, 1),
            "N",
            len(tests),
        )
        if event == T and span == 0.77 and cor:
            pd.DataFrame(
                dict(
                    x=x,
                    y=y,
                    aperture=q,
                    light_fraction=M,
                    loss_ppm=total,
                    model_ppm=center * M,
                    scatter_ppm=np.std(tests, axis=0),
                    prf_fraction=B,
                    neighbour_fraction=pr(*(loc + aux[0][1:])),
                )
            ).to_csv(
                "map_" + f.split(".")[0] + ".csv", index=False, float_format="%.8g"
            )
        W = total[q].sum() - total[-1]
        W0 = tests[:, q].sum(axis=1) - tests[:, -1]
        R = W - (1 - M[-1]) * total[q].sum()
        R0 = W0 - (1 - M[-1]) * tests[:, q].sum(axis=1)
        return [
            f,
            event,
            span,
            cor,
            len(tests),
            total[q].sum(),
            1 - M[-1],
            W,
            W0.std(),
            R,
            R0.std(),
            np.sum(R0 <= R),
            np.min(R0),
            center,
            r0,
            *off,
            *z,
            *sig,
            z[1] / z[0],
            z[2] / z[0],
            sig[1] / abs(z[0]),
            sig[2] / abs(z[0]),
        ]

    result = []
    for span in [0.62, 0.77, 1.06, 1.28]:
        for cor in [False, True]:
            result.append(measure(T, H, span, cor))
    if dt == DT:
        c = K[K.kepler_name.str.endswith(" c")].iloc[0]
        for e in c.koi_time0bk + np.arange(15, 30) * c.koi_period:
            if t.min() + 1 < e < t.max() - 1:
                result.append(measure(e, c.koi_duration / 24, 0.60, True, True))
    return [a for a in result if a]


if __name__ == "__main__":
    output = analyze("pixels.fits.gz") + analyze("spix.fits.gz")
    pd.DataFrame(
        output,
        columns="file event span corr controls sum_ppm wings_fraction wings_ppm wings_sd residual residual_sd n_lower control_min center_ppm loss_chi2 delta_B delta_C free_ppm dx_moment dy_moment scatter_depth scatter_x scatter_y dx dy se_dx se_dy".split(),
    ).to_csv("spatial.csv", index=False, float_format="%.8g")
