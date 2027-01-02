"""Independent TESS response at fixed OGLE phase. No time or period search."""

from space import *


def remove(z, t):
    # project out a separate intercept and slope every 0.6 day
    k = np.floor((t - t.min()) / 0.6).astype(int)
    n = np.bincount(k)
    q = t - (np.bincount(k, t) / np.maximum(n, 1))[k]
    denom = np.bincount(k, q * q)
    return np.array(
        [
            y
            - (np.bincount(k, y) / np.maximum(n, 1))[k]
            - q * (np.bincount(k, y * q) / np.maximum(denom, 1e-12))[k]
            for y in z.T
        ]
    ).T


def extract(r, s, path):
    with fits.open(path, memmap=False) as hd:
        d = hd[1].data
        assert int(hd[0].header["SECTOR"]) == s
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            x, y = WCS(hd[2].header).all_world2pix(r.ra, r.dec, 0)
        ix, iy = np.meshgrid(np.arange(7) - x, np.arange(7) - y)
        R = np.hypot(ix, iy).ravel()
        t = d["TIME"].astype(float) + 7000 - 0.0008
        Y = d["FLUX"].reshape(len(t), -1).astype(float)
        j = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(Y).all(1)
        t, Y = t[j], Y[j]
    if len(t) < 300:
        raise ValueError("too few valid measurements")
    # mask global outliers and estimate background from exterior pixels
    edge = R >= 2.8
    back = np.median(Y[:, edge], axis=1)
    z = Y - back[:, None]
    scatter = np.median(abs(z - np.median(z, axis=0)), axis=1)
    j = scatter < 6 * np.median(scatter)
    z = z[j]
    t = t[j]
    if len(t) < 300:
        raise ValueError("too few filtered measurements")
    a = info(r)
    h = [r.ph1, r.ph2, r.width, r.width2]
    # three-point exposure integration
    dt = np.median(np.diff(t))
    X = sum(design((t - a.E + dt * u) / a.P, h) for u in [-1 / 3, 0, 1 / 3]) / 3
    # regress background modes derived exclusively outside the aperture
    b = remove(z[:, edge], t)
    pcs = np.linalg.svd(b, full_matrices=False)[0][:, :3]
    L = remove(np.column_stack((X[:, 1:5], X[:, 5:].sum(1), pcs)), t)
    M = remove(z, t)
    A = np.linalg.pinv(L)
    coef = A @ M
    residual = M - L @ coef
    k = np.floor((t - t.min()) / 0.6).astype(int)
    mat = np.zeros((k.max() + 1, len(R)))
    np.add.at(mat, k, residual * A[4, :, None])
    profile = np.exp(-0.5 * (R / 0.77) ** 2)
    profile /= profile.sum()
    w = profile / (profile @ profile)
    ap = (R < 1.65).astype(float)
    image = coef[4]

    def detail(w):
        return [image @ w, np.linalg.norm(mat @ w) * 1.05]

    peak = np.argmax(image)
    return [
        len(t),
        t.mean(),
        float(x),
        float(y),
        *detail(w),
        *detail(ap),
        R[peak],
        image[peak],
        dt,
    ], np.stack([image, ix.ravel(), iy.ravel(), np.linalg.norm(mat, axis=0)])


def run():
    log = []
    rows = []
    maps = {}
    catalog()
    for r, s in jobs():
        path, url = retrieve(r, s)
        try:
            out, arr = extract(r, s, path)
            maps[r.name + "_" + str(s)] = arr
            rows.append([r.name, s, *out])
            status = "ok"
        except Exception as err:
            status = type(err).__name__ + " " + str(err)[:80]
            print(r.name, s, status, flush=True)
        log.append(
            [
                r.name,
                s,
                url,
                hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "",
                status,
            ]
        )
    print(len(rows), len(log))
    pd.DataFrame(log, columns=["name", "sector", "url", "sha256", "status"]).to_csv(
        "mast.csv", index=False
    )
    pd.DataFrame(
        rows,
        columns="name sector n t x y response error aperture apError peakRadius peak dt".split(),
    ).to_csv("space.csv", index=False, float_format="%.8g")
    np.savez_compressed(C / "diff_maps.npz", **maps)


if __name__ == "__main__":
    run()
