"""Local image matching as a check on the peaks found in 7-pixel cutouts."""

from widecheck import *
from subtract import templates


def difference(s, a=None, c=None):
    if a is None:
        a = np.load(C / f"wide{s}.npz")
    t, m, x, y = a["t"], a["m"].astype(float), a["x"], a["y"]
    yy, xx = np.indices(m.shape[1:])
    rx = xx - x
    ry = yy - y
    r = np.hypot(rx, ry)
    if c is None:
        c = (
            pd.read_csv("alias_evidence.csv")
            .query("grid==3036")
            .set_index("sector")
            .loc[s]
            .expected
        )
    dt = t - c
    ref = np.nanmedian(m[(abs(dt) > 3) & (abs(dt) < 8)], 0)
    mid = len(r) // 2
    good = (
        (r > 5)
        & (abs(xx - mid) < mid - 2)
        & (abs(yy - mid) < mid - 2)
        & np.isfinite(ref)
    )
    X = np.stack(
        [np.ones_like(r), rx, ry]
        + [
            np.roll(ref, (i, j), axis=(0, 1))
            for i in range(-1, 2)
            for j in range(-1, 2)
        ],
        axis=-1,
    )
    # Learn a convolution kernel plus plane, no temporal regressors
    keep = r < 4.5
    A = X[good]
    d = m[:, good]
    X0 = X[keep]
    w = np.ones(len(A))
    for _ in range(4):
        B = np.linalg.lstsq(A * w[:, None], d.T * w[:, None], rcond=None)[0].T
        res = d - B @ A.T
        sig = np.median(abs(res), 0)
        w = np.clip(np.median(sig) / sig, 0.1, 1.0)
    res = m[:, keep] - B @ X0.T
    quality = np.median(abs(d - B @ A.T), axis=1)
    j = quality < 3 * np.median(quality)
    return t[j], res[j], rx[keep], ry[keep], c, quality[j]


def run():
    rows = []
    images = []
    bins = []
    obs = []
    for s in [2, 39]:
        t, m, x, y, c, q = difference(s)
        r = np.hypot(x, y)
        u = t - c
        X, others = templates(t)
        print("templates", len(others))
        g = np.exp(-0.5 * (r / 0.77) ** 2)
        w = g.sum() * g / (g @ g)
        gap = np.flatnonzero(np.diff(t) > 0.65)
        z = np.column_stack((np.ones(len(u)), u, u**2, u > 1, X))
        idx = abs(u) > 2.6
        b = np.linalg.lstsq(z[idx], m[idx], rcond=None)[0]
        clean = m - X @ b[4:]
        for name, R in [("kernel", m), ("neighbours", clean)]:
            for k in [0, 1]:
                j = abs(u) < 5
                h = profile(u, 0, 0, 0.913, 0.316, 0.219, 1)
                a = np.column_stack((np.ones(len(t)), u, (u > 1) * k, -h))
                beta = np.linalg.lstsq(a[j], R[j], rcond=None)[0]
                v = beta[-1]

                def fun(p):
                    dx, dy, width, amp, level = p
                    model = (
                        amp * np.exp(-0.5 * ((x - dx) ** 2 + (y - dy) ** 2) / width**2)
                        + level
                    )
                    return (v - model)[r < 2.5]

                f = least_squares(
                    fun,
                    [0, 0, 0.75, 5, 0],
                    bounds=([-2, -2, 0.35, 0, -10], [2, 2, 1.4, 50, 10]),
                    loss="soft_l1",
                    f_scale=0.5,
                )
                residual = R - a[:, :-1] @ beta[:-1]
                obs.append(
                    [s, name, k, v @ w, v[r < 1.65].sum(), *f.x, np.std(fun(f.x))]
                )
                if name == "neighbours" and not k:
                    for i in range(len(v)):
                        images.append([s, x[i], y[i], v[i]])
                    for left in np.arange(-5, 5, 0.2):
                        ix = (u >= left) & (u < left + 0.2)
                        if ix.any():
                            v0 = -residual[ix] @ w
                            bins.append(
                                [
                                    s,
                                    t[ix].mean(),
                                    u[ix].mean(),
                                    sum(ix),
                                    np.median(v0),
                                    np.std(v0),
                                    np.median(h[ix]),
                                    np.median(q[ix]),
                                ]
                            )
        # directly compare against displaced control dates using the unadjusted difference curve
        for i in range(len(t)):
            if abs(u[i]) < 6:
                rows.append(
                    [
                        s,
                        t[i],
                        u[i],
                        -m[i] @ w,
                        -clean[i] @ w,
                        -clean[i, r < 1.65].sum(),
                        q[i],
                    ]
                )
    for name, rr, col in [
        (
            "kernel",
            obs,
            "sector type reset signal aperture dx dy width amplitude level rms",
        ),
        ("kernelbins", bins, "sector time dt n loss scatter template field"),
        ("kernelimage", images, "sector x y loss"),
        ("kernelseries", rows, "sector time dt raw loss aperture field"),
    ]:
        d = pd.DataFrame(rr, columns=col.split())
        d.to_csv(name + ".csv", index=False, float_format="%.10g")
        if name == "kernel":
            print(d.round(3).to_string(index=False))


if __name__ == "__main__":
    run()
