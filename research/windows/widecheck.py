"""Check wider pixel trends and image localization with no near-target nuisance pixels."""

from event import *


def loadwide(s):
    a = np.load(C / f"wide{s}.npz")
    t, m, x, y = a["t"], a["m"].astype(float), a["x"], a["y"]
    yy, xx = np.indices(m.shape[1:])
    rx = xx - x
    ry = yy - y
    r = np.hypot(rx, ry)
    m -= np.nanmedian(m[:, r > 5], axis=1)[:, None, None]
    f = m[:, r > 5]
    f -= np.nanmedian(f, axis=0)
    f /= np.maximum(1.4826 * np.nanmedian(abs(f), axis=0), 1.0)
    ok = np.nanmedian(abs(f), axis=1) < 4
    f = np.nan_to_num(f[ok]).clip(-6, 6)
    pc = np.linalg.svd(f, full_matrices=False)[0]
    return t[ok], m[ok], pc, rx, ry, r


def run():
    rows = []
    bins = []
    images = []
    for s in [2, 39]:
        t, m, pc, x, y, r = loadwide(s)
        c = (
            pd.read_csv("alias_evidence.csv")
            .query("grid==3036")
            .set_index("sector")
            .loc[s]
            .expected
        )
        dt = t - c
        w = np.exp(-0.5 * (r / 0.77) ** 2)
        w = w.sum() * w / (w * w).sum()
        peak = (abs(x) < 1) & (abs(y) < 1)
        gap = np.flatnonzero(np.diff(t) > 0.65)
        print(s, "gaps", dt[gap], dt[gap + 1])
        local = abs(dt) < 5
        h = profile(dt, 0, 0, 0.913, 0.316, 0.219, 1)
        a = m.reshape(len(m), -1)
        for k in [0, 2, 4, 8, 12, 20]:
            for reset in [False, True]:
                b = np.column_stack((np.ones(len(t)), dt, pc[:, :k]))
                if reset:
                    b = np.column_stack((b, dt > 1))
                z = np.column_stack((b, -h))
                i = np.linalg.pinv(z[local])
                beta = i @ a[local]
                image = beta[-1].reshape(r.shape)
                # projection of a unit template onto the orthogonal complement
                remain = (
                    h[local]
                    - b[local] @ np.linalg.lstsq(b[local], h[local], rcond=None)[0]
                )
                control = np.array(
                    [
                        (np.roll(w, (u, v), axis=(0, 1)) * image).sum()
                        for u in range(-14, 15, 3)
                        for v in range(-14, 15, 3)
                        if np.hypot(u, v) > 5
                    ]
                )
                response = (image * w).sum()
                offset = r.ravel()[np.where(r < 2, image, -np.inf).argmax()]
                rows.append(
                    [
                        s,
                        k,
                        reset,
                        local.sum(),
                        np.linalg.norm(remain)
                        / np.std(h[local])
                        / np.sqrt(local.sum()),
                        response,
                        image[peak].sum(),
                        offset,
                        len(control),
                        sum(control >= response),
                        np.median(control),
                        np.std(control),
                    ]
                )
                if k == 8 and reset:
                    for iy, ix in zip(*np.where(r < 3.8)):
                        images.append([s, x[iy, ix], y[iy, ix], image[iy, ix]])
                    yy = -((a - b @ beta[:-1]) @ w.ravel())
                    for left in np.arange(-4, 4, 0.2):
                        j = (dt >= left) & (dt < left + 0.2)
                        if j.any():
                            bins.append(
                                [
                                    s,
                                    t[j].mean(),
                                    dt[j].mean(),
                                    sum(j),
                                    np.median(yy[j]),
                                    np.std(yy[j]),
                                    np.median(h[j]),
                                ]
                            )
    for name, rr, col in [
        (
            "widecheck",
            rows,
            "sector pc reset n fraction signal central peakOffset controls asHigh median std",
        ),
        ("widebins", bins, "sector time dt n loss scatter template"),
        ("wideimage", images, "sector x y loss"),
    ]:
        d = pd.DataFrame(rr, columns=col.split())
        d.to_csv(name + ".csv", index=False, float_format="%.9g")
        if name == "widecheck":
            print(d.round(2).to_string(index=False))


if __name__ == "__main__":
    run()
