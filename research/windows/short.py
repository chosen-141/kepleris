"""Cross-telescope test using fixed windows near the OGLE recovery."""

from tess import *


def reduce(t, y, pc, center):
    u = t - center
    j = (abs(u) < 1.5) & (abs(u) > 0.34)
    base = np.column_stack((np.ones(len(t)), u, pc))
    out = base @ np.linalg.lstsq(base[j], y[j], rcond=1.0e-6)[0] - y
    return out


def run():
    h = np.load(C / "s64_fine.npz")
    t = h["t"]
    Y = h["Y"].astype(float)
    x, y = h["x"], h["y"]
    R = np.hypot(x, y)
    edge = R > 2.6
    m = Y - np.median(Y[:, edge], axis=1)[:, None]
    good = np.median(abs(m - np.median(m, axis=0)), axis=1)
    j = good < 4 * np.median(good)
    t = t[j]
    m = m[j]
    pc = np.linalg.svd(m[:, edge] - np.median(m[:, edge], axis=0), full_matrices=False)[
        0
    ][:, :4]
    profile = np.exp(-0.5 * (R / 0.77) ** 2)
    profile /= profile.sum()
    w = profile / (profile @ profile)
    ap = (R < 1.65).astype(float)
    c = 10046.5
    rows = []
    for k in [0, 2, 4]:
        z = reduce(t, m, pc[:, :k], c)
        for a, b in [(-0.17, 0.05), (-0.03, 0.06), (-0.1, 0.1), (-0.23, 0.10)]:
            v = z[(t >= c + a) & (t < c + b)].mean(axis=0)
            peak = v.argmax()
            rows.append([k, a, b, w @ v, ap @ v, R[peak], x[peak], y[peak]])
    print(np.array(rows).round(3))
    pd.DataFrame(
        rows, columns="pcs start stop prf aperture radius dx dy".split()
    ).to_csv("centroid.csv", index=False)
    z = reduce(t, m, pc, c)
    # Find start/stop with a trapezoid, used only for descriptive timing
    b = abs(t - c) < 0.45

    def func(q):
        t0, d, f, a, h = q
        return h + a * np.clip((d - abs(t[b] - t0)) / f, 0, 1) - z[b] @ w

    res = least_squares(
        func,
        [10046.4, 0.16, 0.075, 7, 0],
        bounds=([10046.1, 0.03, 0.01, 0, -5], [10046.8, 0.35, 0.30, 30, 5]),
        loss="soft_l1",
        f_scale=5,
    )
    print("fit", res.x)
    tbl = []
    for i in np.arange(-0.5, 0.51, 0.025):
        j = (t >= c + i) & (t < c + i + 0.025)
        if j.sum():
            tbl.append(
                [
                    t[j].mean(),
                    j.sum(),
                    (z[j] @ w).mean(),
                    (z[j] @ ap).mean(),
                    (z[j] @ w).std() / j.sum() ** 0.5,
                ]
            )
    pd.DataFrame(tbl, columns="time n lost apLost error".split()).to_csv(
        "sector64.csv", index=False, float_format="%.10g"
    )
    v = z[(t >= c - 0.17) & (t < c + 0.05)].mean(axis=0)
    pd.DataFrame(np.column_stack((x, y, v)), columns=["dx", "dy", "lost"]).to_csv(
        "delta_image.csv", index=False, float_format="%.7g"
    )
    print(v.reshape(7, 7).round(2))


if __name__ == "__main__":
    run()
