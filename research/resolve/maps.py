"""Locate variable light on CFHT exposures without forcing the faint star's coordinates."""

from predict import *
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize_scalar


def fieldmaps(D):
    y, x = np.mgrid[-14:15, -14:15]
    r = np.hypot(x, y)
    reg = r <= 12.5
    e, n = np.meshgrid(np.arange(-2.5, 2.51, 0.05), np.arange(-2.5, 2.51, 0.05))
    yy, xx = np.mgrid[-16:17, -16:17]
    out = []
    for p in D.itertuples():
        a = np.load(cache / (p.id + "_fit.npz"))
        V = a["V"].astype(float)
        T = np.median(V[a["ok"]], axis=0)
        A = np.stack([T, *np.gradient(T), x, y, np.ones_like(x)])[:, reg].T
        w = 1 / np.sqrt(0.1 + np.maximum(0, T[reg]))
        # Remove primary profile, centering and sky in every image.
        co = np.linalg.lstsq(A * w[:, None], V[0, reg] * w, rcond=None)[0]
        diff = np.zeros_like(T)
        diff[reg] = (V[0, reg] - A @ co) / co[0]
        # Weighted matched-filter score, normalized to a unit-source response far from the core.
        from scipy.signal import correlate2d

        W = np.zeros_like(T)
        W[reg] = w**2
        H = correlate2d(W * diff, T, mode="same") / np.sum(T * T) / 10
        xy = np.column_stack([e.ravel(), n.ravel()]) @ a["beta"][1:]
        score = map_coordinates(H, [14 + xy[:, 1], 14 + xy[:, 0]], order=1)
        out.append(score)
    scores = np.array(out)
    rows = []
    tiles = {}
    for name, group in [
        ("all", D),
        ("griz", D[D.b != "u"]),
        ("g", D[D.b == "g"]),
        ("r", D[D.b == "r"]),
        ("iz", D[D.b.isin(["i", "z"])]),
    ]:
        for key in ["band", "night"]:
            levels = (
                group.band
                if key == "band"
                else (group.band + "_" + group.night.astype(str))
            )
            x0 = demean(group.loss.values, levels.values)
            m = (-x0 @ scores[group.index] / (x0 @ x0)).reshape(e.shape)
            imax = np.argmax(m)
            rows.append([name, key, len(x0), e.flat[imax], n.flat[imax], m.max()])
            tiles[name + "_" + key] = m
    np.savez_compressed(cache / "maps.npz", e=e, n=n, **tiles)
    z = pd.DataFrame(
        rows, columns=["bands", "group", "count", "east", "north", "response"]
    )
    z.to_csv("sky.csv", index=False, float_format="%.8g")
    print(z)


def common(A):
    # Equal weight within each image. Profile out the reference contrast separately in each filter.
    def frac(a, metric):
        g = a.band.values
        y = a[metric].values
        x = a.loss.values

        def score(f):
            z = 1 - f * x
            return sum(
                np.sum(
                    (
                        y[g == k]
                        - z[g == k] * (z[g == k] @ y[g == k]) / (z[g == k] @ z[g == k])
                    )
                    ** 2
                )
                for k in np.unique(g)
            )

        return minimize_scalar(score, bounds=(-1, 1), method="bounded").x

    rows = []
    for n, B in [
        ("griz", A.query("b!='u'")),
        ("gr", A[A.b.isin(["g", "r"])]),
        ("all", A),
    ]:
        for method in ["contrast", "ap"]:
            p = frac(B, method)
            t = np.array([frac(B[B.night != k], method) for k in np.unique(B.night)])
            rows.append([n, method, p, np.std(t) * np.sqrt(len(t) - 1), min(t), max(t)])
    z = pd.DataFrame(
        rows, columns=["bands", "method", "fraction", "jackknife", "low", "high"]
    )
    print(z)
    z.to_csv("common.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    A = load()
    common(A)
    fieldmaps(A)
