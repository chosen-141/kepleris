"""Two-source Kepler PRF test with a contrast orthogonal to noise in summed aperture flux."""

from timing import *
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from scipy.spatial import Delaunay
from functools import lru_cache
import gzip, io


@lru_cache(maxsize=4)
def readprf(mod):
    xy = []
    samples = []
    with fits.open(C / f"kplr{mod:02d}.2_2011265_prf.fits") as hs:
        for h in hs[1:]:
            assert h.header["CDELT1P"] == h.header["CDELT2P"] == 0.02
            xy.append([h.header["CRVAL1P"], h.header["CRVAL2P"]])
            samples.append(h.data.astype(float))
    return Delaunay(xy), np.array(samples)


def prepare(path, extra=False):
    with fits.open(io.BytesIO(gzip.decompress(path.read_bytes()))) as h:
        q = h[0].header["QUARTER"]
        mod = h[0].header["MODULE"]
        assert h[0].header["OUTPUT"] == 2
        d = h[1].data
        w = WCS(h[2].header)
        nominal = w.wcs.crpix - 1
        a = np.radians(137)
        delta = np.linalg.solve(
            3600 * w.pixel_scale_matrix, 1.83 * np.array([np.sin(a), np.cos(a)])
        )
        tri, samples = readprf(mod)
        xy = nominal + np.array([h[2].header["CRVAL1P"], h[2].header["CRVAL2P"]])
        index = tri.find_simplex(xy)
        assert index >= 0
        u = tri.transform[index, :2] @ (xy - tri.transform[index, 2])
        template = np.einsum(
            "i,ijk->jk", np.r_[u, 1 - u.sum()], samples[tri.simplices[index]]
        )
        sel = (h[2].data & 1) > 0
        y, x = np.where(sel)
        ap = (h[2].data[sel] & 2) > 0
        t = d["TIME"].astype(float)
        pix = d["FLUX"].astype(float)[:, sel]
        pos = np.column_stack([d["POS_CORR1"], d["POS_CORR2"]])
        flag = (
            (d["QUALITY"] == 0)
            & np.isfinite(t)
            & np.isfinite(pix).all(1)
            & np.isfinite(pos).all(1)
        )
        t, pix, pos = t[flag], pix[flag], pos[flag]
    img = np.median(pix, axis=0)
    sap = img[ap].sum()

    def psf(xy):
        loc = np.array([y - xy[1], x - xy[0]])
        return np.maximum(
            map_coordinates(template, 274.5 + 50 * loc, order=1, mode="constant"), 0.0
        )

    def model(xy):
        return psf(xy) + 10 ** (-4.1 / 2.5) * psf(xy + delta)

    def diff(params):
        pos = params[:2]
        scale, base = params[2:]
        return (img / sap - scale * model(pos) - base) * 1000

    params = least_squares(diff, np.r_[nominal, 1.0, 0.0], loss="soft_l1", f_scale=2).x
    xy = params[:2]

    def unit(v):
        return v / v[ap].sum()

    p = unit(psf(xy))
    s = unit(psf(xy + delta))
    # Empirical primary, with the calibrated differential template retained for the neighbor.
    emp = unit(
        np.maximum(
            img / sap - params[3] - params[2] * 10 ** (-4.1 / 2.5) * psf(xy + delta), 0
        )
    )
    shifted = unit(np.maximum(emp + s - p, 0))
    out = allow(t, what="ABCbcd")
    # Reference-star pointing model derived from time differences outside all proposed events.
    dx, dy = (pos - np.median(pos, axis=0)).T
    design = np.column_stack([dx, dy, dx**2, dy**2, dx * dy])
    gap = np.diff(t) < 0.022
    ok = out[1:] & out[:-1] & gap
    step = np.median(np.diff(t))
    raw = 1e6 * (pix - img) / sap
    coef = np.linalg.lstsq(
        np.diff(design, axis=0)[ok], np.diff(raw, axis=0)[ok], rcond=None
    )[0]
    residual = raw - design @ coef
    info = dict(
        q=q,
        module=mod,
        n=len(t),
        npix=len(x),
        sap_n=ap.sum(),
        sap_flux=sap,
        nom_x=nominal[0],
        nom_y=nominal[1],
        fit_x=xy[0],
        fit_y=xy[1],
        dx=delta[0],
        dy=delta[1],
        rel_misfit=np.linalg.norm(diff(params)) * 1e-3 / np.linalg.norm(img / sap),
        cosine=p @ s / (np.linalg.norm(p) * np.linalg.norm(s)),
    )
    if extra:
        gaia = pd.read_csv(D / "pair_metrics.csv").iloc[0]
        gaia_angle = np.deg2rad(gaia.pa_deg)
        gaia_delta = np.linalg.solve(
            3600 * w.pixel_scale_matrix,
            gaia.separation_as * np.array([np.sin(gaia_angle), np.cos(gaia_angle)]),
        )
        positions = np.array(
            [
                xy + gaia_delta,
                xy + gaia_delta + [0.04, 0],
                xy + gaia_delta + [-0.04, 0],
                xy + gaia_delta + [0, 0.04],
                xy + gaia_delta + [0, -0.04],
            ]
        )
        alternatives = np.stack([unit(psf(position)) for position in positions])
        return info, t, ap, p, s, step, residual, alternatives
    return info, t, ap, p, s, emp, shifted, step, residual, raw


def diffs(time, vals, step, centers, h):
    for center in centers:
        i, j = np.searchsorted(time, [center - 1.75 * h, center + 1.75 * h])
        dt = time[i:j] - center
        if (np.abs(dt) < 0.5 * h).sum() < 0.4 * h / step:
            continue
        if min(np.sum(dt < -0.75 * h), np.sum(dt > 0.75 * h)) < max(2, 0.25 * h / step):
            continue
        w = coeff(dt / h, pulse(dt, h, step))
        yield center, w @ vals[i:j], w @ w


def noise_matrix(samples):
    med = np.median(samples, axis=0)
    sc = np.maximum(mad(samples), 0.1)
    z = np.max(np.abs(samples - med) / sc, axis=1)
    limit = max(5, np.quantile(z, 0.90))
    keep = samples[z <= limit]
    cov = np.atleast_2d(np.cov(keep.T))
    # Tikhonov shrinkage, stronger when training set is short.
    a = np.clip((cov.shape[0] + 1) / len(keep), 0.06, 0.35)
    return (1 - a) * cov + a * np.diag(np.diag(cov)) + np.eye(len(sc)) * 0.001


def estimator(cov, profiles):
    CiX = np.linalg.solve(cov, profiles)
    return np.linalg.solve(profiles.T @ CiX, CiX.T)


def main():
    t0 = monotonic()
    rng = np.random.default_rng(86898)
    reps = 8192
    metadata = []
    image = []
    record = []
    cache = {}
    for f in sorted(C.glob("kplr*lpd*gz")):
        r, t, ap, p, s, emp, shifted, step, res, raw = prepare(f)
        metadata.append(r)
        q = r["q"]
        print(
            q, r["n"], round(r["rel_misfit"], 4), round(monotonic() - t0, 1), flush=True
        )
        off = allow(t, what="ABCbcd")
        for k, (period, e, h, depth) in clocks.items():
            ok = allow(t, k)
            centers = e + period * np.arange(-20, 260)
            centers = centers[(centers > t.min() - h) & (centers < t.max() + h)]
            on = list(diffs(t[ok], np.column_stack([res, raw])[ok], step, centers, h))
            if not on:
                continue
            noise = list(
                diffs(
                    t[off],
                    np.column_stack([res, raw])[off],
                    step,
                    np.arange(t.min(), t.max(), h * 0.39),
                    h,
                )
            )
            v = np.array([a / np.sqrt(b) for _, a, b in noise])
            if len(v) < 30:
                continue
            for i0, (center, loss, scale) in enumerate(on):
                for pixel in range(len(ap)):
                    image.append(
                        dict(
                            signal=k,
                            q=q,
                            mid=center,
                            column_index=pixel,
                            sap=int(ap[pixel]),
                            primary=p[pixel],
                            companion=s[pixel],
                            empirical=emp[pixel],
                            loss=loss[pixel],
                            raw_loss=loss[len(ap) + pixel],
                            w2=scale,
                        )
                    )
            split = np.arange(len(ap))
            indices = rng.integers(0, len(v), size=(len(on), reps))
            for name, ix, p1, p2 in [
                ("prf", split, p, s),
                ("aperture", split[ap], p, s),
                ("empirical", split, emp, shifted),
                ("no_pointing", split, p, s),
            ]:
                use = ix + (len(ap) if name == "no_pointing" else 0)
                X = np.column_stack([p1[ix], p2[ix]])
                vec = ap[ix].astype(float)
                sims = v[:, use]
                cov = noise_matrix(sims)
                joint = estimator(cov, X)
                # Also impose w.T @ C @ aperture = 0. In the adopted covariance model the contrast
                # is independent of a sum-selected Gaussian fluctuation. Actual covariance checked below.
                mode = cov @ vec
                orth = estimator(
                    cov, np.column_stack([X, mode / np.linalg.norm(mode)])
                )[:2]
                weights = np.vstack([vec, joint, orth])
                errors = np.einsum("ij,ij->i", weights @ cov, weights) ** 0.5
                simulated = sims @ weights.T
                for it, (center, loss, scale) in enumerate(on):
                    idx = indices[it]
                    obs = weights @ loss[use]
                    err = errors * np.sqrt(scale)
                    null = simulated[idx] * np.sqrt(scale)
                    cache.setdefault((k, name), []).append((q, obs, err, null))
                    record.append(
                        dict(
                            signal=k,
                            q=q,
                            model=name,
                            mid=center,
                            ntrain=len(noise),
                            sap=obs[0],
                            primary=obs[1],
                            companion=obs[2],
                            primary_orth=obs[3],
                            companion_orth=obs[4],
                            err_primary=err[1],
                            err_companion=err[2],
                            err_primary_orth=err[3],
                            err_companion_orth=err[4],
                        )
                    )
    summary = []
    for (k, name), lst in cache.items():
        x = np.array([v[1] for v in lst])
        se = np.array([v[2] for v in lst])
        qs = np.array([v[0] for v in lst])
        w = se**-2
        w /= w.sum(axis=0)
        vals = np.sum(w * x, axis=0)
        sims = sum(v[3] * w[i] for i, v in enumerate(lst))
        # Trial means under off-event windows, and the expected response to fixed-amplitude implants.
        std = sims.std(axis=0, ddof=1)
        jack = [
            np.average(x[qs != q], weights=w[qs != q], axis=0) for q in np.unique(qs)
        ]
        depth = clocks[k][-1]
        for i, key in enumerate(
            ("aperture", "primary", "companion", "primary_orth", "companion_orth")
        ):
            tail = (1 + np.sum(sims[:, i] >= vals[i])) / (1 + len(sims))
            summary.append(
                dict(
                    signal=k,
                    model=name,
                    component=key,
                    events=len(lst),
                    quarters=len(np.unique(qs)),
                    depth=vals[i],
                    off_se=std[i],
                    off_mad=mad(sims[:, i]),
                    noise_mean=sims[:, i].mean(),
                    tail=tail,
                    aperture_r=np.corrcoef(sims[:, 0], sims[:, i])[0, 1],
                    recover_half=np.mean(sims[:, i] + depth > depth / 2),
                    reject_half=np.mean(sims[:, i] < depth / 2),
                    loo_low=np.min(jack, axis=0)[i],
                    loo_high=np.max(jack, axis=0)[i],
                    draws=len(sims),
                )
            )
    for f, table in [
        ("geometry", metadata),
        ("images", image),
        ("source_events", record),
        ("source_scores", summary),
    ]:
        table = pd.DataFrame(table)
        if f in ["images", "source_events"]:
            (D / "pixels").mkdir(exist_ok=True)
            for q, sub in table.groupby("q"):
                sub.to_csv(
                    D / "pixels" / f"{f}_q{q:02d}.csv",
                    index=False,
                    float_format="%.10g",
                )
        else:
            table.to_csv(D / (f + ".csv"), index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
