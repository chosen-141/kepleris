"""Empirical PSF measurements at the HST position on individual CFHT exposures."""

from hst import *
from scipy.ndimage import maximum_filter, gaussian_filter
from scipy.spatial.distance import cdist
from astropy.io import fits
from scipy.linalg import lstsq

G = field(115)


def delta(year):
    # Linear interpolation of the two independent HST F814W positions. Avoid using measured brightness.
    a = pd.read_csv("hst.csv").query("band=='F814W'").sort_values("mjd")
    frac = (year - Time(float(a.mjd.iloc[0]), format="mjd").jyear) / (
        np.diff(a.mjd)[0] / 365.25
    )
    return (
        a[["e_rel", "n_rel"]].values[0]
        + frac * np.diff(a[["e_rel", "n_rel"]].values, axis=0)[0]
    )


def center(D, p, r=5):
    y, x = np.mgrid[-r : r + 1, -r : r + 1].reshape(2, -1)
    X, Y = np.rint(p).astype(int).T
    u, v = X[:, None] + x, Y[:, None] + y
    d = D[v, u].astype(float)
    sky = np.median(d[:, x * x + y * y > (r - 0.7) ** 2], axis=1)
    w = d - sky[:, None]
    for j in range(6):
        r2 = (u - X[:, None]) ** 2 + (v - Y[:, None]) ** 2
        W = np.maximum(w, 0) * np.exp(-r2 / 9)
        X = (W * u).sum(1) / np.maximum(1, W.sum(1))
        Y = (W * v).sum(1) / np.maximum(1, W.sum(1))
    return np.stack([X, Y], axis=1)


def plate(D, h, year):
    # Find a translation from candidate offsets, then fit a local linear plate.
    med = np.nanmedian(D)
    S = np.nanmedian(abs(D - med)) * 1.4826
    A = gaussian_filter(np.nan_to_num(D - med, nan=0).clip(-S * 5, 64000), 1.1)
    y, x = np.nonzero((A == maximum_filter(A, 7)) & (A > 7 * S))
    i = (x > 10) & (x < D.shape[1] - 11) & (y > 10) & (y < D.shape[0] - 11)
    p = center(D, np.column_stack([x[i], y[i]]))
    p = p[np.all(np.isfinite(p), axis=1)]
    sky = shifted(G, year)
    origin = np.array(D.shape[::-1]) / 2
    M = (
        np.array([[h["CD1_1"], h.get("CD1_2", 0)], [h.get("CD2_1", 0), h["CD2_2"]]])
        * 3600
    )
    uv = (sky - [(ra - gx) * sx, (dec - gy) * 3600]) @ np.linalg.inv(M.T) + origin
    d = (p[:, None, :] - uv[None, :, :]).reshape(-1, 2)
    B = np.histogram2d(*d.T, bins=240, range=((-120, 120), (-120, 120)))[0]
    k = np.unravel_index(np.argmax(gaussian_filter(B, 1.25)), B.shape)
    guess = uv + np.array(k) - 119.5
    H = np.column_stack([np.ones(len(sky)), sky])
    for tol in [4, 2, 1.3, 1, 0.85]:
        di, j = cKDTree(p).query(guess)
        m = (di < tol) & (G.phot_g_mean_mag.values < 20.5)
        if m.sum() < 9:
            raise ValueError(f"only {m.sum()} matches")
        beta = np.linalg.lstsq(H[m], p[j[m]], rcond=None)[0]
        guess = H @ beta
    rms = np.median(np.linalg.norm(guess[m] - p[j[m]], axis=1))
    return guess, beta, di, j, p, rms, med, S


def sample(D, P, r=14):
    y, x = np.mgrid[-r : r + 1, -r : r + 1]
    return map_coordinates(
        D, [P[:, 1, None, None] + y, P[:, 0, None, None] + x], order=3, mode="nearest"
    )


def single(path):
    D, h = fits.getdata(path, header=True)
    D = D.astype(float)
    year = Time(h["MJD-OBS"], format="mjd").jyear
    guess, beta, di, j, p, rms, med, S = plate(D, h, year)
    sat = h.get("SATURATE", 64000) or 64000
    if sat < 1000:
        sat = 65000
    H, W = D.shape
    x, y = guess.T
    sep = cKDTree(guess).query(guess, k=2)[0][:, 1]
    use = (x > 18) & (x < W - 18) & (y > 18) & (y < H - 18) & (di < 0.82) & (sep > 17)
    if di[0] > 0.83 or x[0] < 16 or x[0] > W - 16 or y[0] < 16 or y[0] > H - 16:
        raise ValueError(f"off {di[0]:.2f} {x[0]:.1f} {y[0]:.1f}")
    use[0] = True
    idx = np.flatnonzero(use)
    xy = p[j[idx]]
    D = np.nan_to_num(D, nan=med)
    # Avoid ringing from extreme defective rows near older mosaic boundaries.
    D = np.clip(D, med - 20 * S, sat * 1.15)
    V = sample(D, xy)
    Y, X = np.mgrid[-14:15, -14:15]
    r = np.hypot(X, Y)
    V -= np.median(V[:, (r > 11) & (r < 14)], axis=1)[:, None, None]
    peak = V[:, 14, 14].copy()
    ok = (
        (peak > 22 * S)
        & (V.max((1, 2)) + med < 0.93 * sat)
        & (V[:, r > 10].max(1) < 0.50 * peak)
    )
    ok[0] = False
    if sum(ok) < 5 or peak[0] < 12 * S or peak[0] + med > 0.95 * sat:
        raise ValueError(f"no refs {sum(ok)} {peak[0]:.1f} {S:.1f}")
    V /= peak[:, None, None]
    T = np.median(V[ok], axis=0)
    width = 2 * np.sqrt((T > 0.5).sum() / np.pi)
    dx, dy = delta(year) @ beta[1:]
    # Derivatives permit centering differences. Estimate a plane below both sources.
    Ty, Tx = np.gradient(T)
    C = map_coordinates(T, [Y - dy + 14, X - dx + 14], order=3, mode="nearest")
    F = np.stack([T, C, Tx, Ty, np.ones_like(T), X, Y])
    reg = (r <= 11) & (np.hypot(X - dx, Y - dy) < 15)
    A = F[:, reg].T
    z = V[:, reg].T
    wt = (1 / np.sqrt(0.1 + np.maximum(0, A[:, 0])))[:, None]
    coeff = np.linalg.lstsq(wt * A, wt * z, rcond=1e-7)[0]
    resid = z - A @ coeff
    ratios = coeff[1] / coeff[0]
    ctrl = ratios[ok]
    scale = 1.4826 * np.median(abs(ctrl - np.median(ctrl)))
    # Circular sum centered on the companion, minus rotated aperture on opposite side.
    near = np.hypot(X - dx, Y - dy) < 2.75
    far = np.hypot(X + dx, Y + dy) < 2.75
    ramp = (V[:, near].sum(1) - V[:, far].sum(1)) / V[:, r < 2.75].sum(1)
    np.savez_compressed(
        cache / (path.stem + "_fit.npz"),
        V=V.astype("f4"),
        ok=ok,
        idx=idx,
        xy=xy,
        peak=peak,
        beta=beta,
        offset=[dx, dy],
        ratios=ratios,
        ramp=ramp,
    )
    return dict(
        id=path.stem,
        band=h.get("FILTER", "?"),
        width=width,
        rms=rms,
        n=sum(ok),
        dx=dx,
        dy=dy,
        peak=peak[0],
        sky=med,
        noise=S,
        primary=coeff[0, 0],
        ratio=ratios[0],
        control=np.median(ctrl),
        scatter=scale,
        ap=ramp[0] - np.median(ramp[ok]),
        mae=np.median(abs(resid[:, 0])),
        x_pixel=xy[0, 0],
        y_pixel=xy[0, 1],
    )


def run():
    t = table()
    out = []
    fail = []
    for p in sorted(cache.glob("*p.fits")):
        try:
            v = single(p)
            out.append(v)
            if len(out) % 20 == 0:
                print(
                    len(out),
                    len(fail),
                    v["id"],
                    v["band"],
                    round(v["width"], 2),
                    round(v["ratio"], 3),
                    flush=True,
                )
        except Exception as e:
            fail.append([p.stem, str(e)[:85]])
            if len(fail) < 6:
                print(p.stem, str(e)[:120], flush=True)
    pd.DataFrame(fail, columns=["id", "reason"]).to_csv("skipped.csv", index=False)
    print("done", len(out), len(fail))
    a = pd.DataFrame(out).merge(
        t[["id", "bk", "phase", "t_exptime", "instrument_name"]]
    )
    a["contrast"] = a.ratio - a.control
    a.to_csv("cfht.csv", index=False, float_format="%.8g")
    print(a.groupby("band")[["contrast", "ap", "width", "scatter", "rms"]].median())
    print(
        a.sort_values("phase")
        .query("width<5")[["id", "band", "width", "phase", "contrast", "ap", "scatter"]]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
