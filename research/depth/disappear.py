"""LMC-01166. Can cadence by itself hide the early eclipses?"""

from validate import *


def run():
    r = next(pd.read_csv("targets.csv").itertuples(index=False))
    assert r.name == "OGLE-LMC-ECL-01166"
    t, p, f, s = phot(info(r), "4I")
    h = [r.ph1, r.ph2, r.width, r.width2]
    start = t < 6200
    late = t >= 6800
    h = shape(p[start], f[start], s[start], h)
    b, e, _ = fit(p[start], f[start], s[start], h)
    rows = []
    for band in ("3I", "4I", "4V"):
        T, P, F, S = phot(info(r), band)
        for low, high in [(0, 5100), (5100, 6200), (6200, 6800), (6800, 12000)]:
            j = (T >= low) & (T < high)
            if not j.any():
                continue
            rows.append(
                [
                    band,
                    low,
                    len(T[j]),
                    T[j].min(),
                    T[j].max(),
                    F[j].min(),
                    np.median(F[j]),
                    (F[j] < 0.95).sum(),
                ]
            )
    pd.DataFrame(
        rows, columns="band start n first last minFlux medianFlux deep".split()
    ).to_csv("visibility.csv", index=False)
    rng = np.random.default_rng(671)
    model = []
    # Test grid of linear frequencies extending over hundreds of phase aliases
    u = t[late] - t[late].mean()
    for width in [1, 0.5, 0.25]:
        w = h.copy()
        w[2:] *= width
        values = []
        for _ in range(100):
            x = (
                p[late]
                + rng.uniform(-0.01, 0.01, (1000, 1)) * u / r.P
                + rng.uniform(-0.5, 0.5, (1000, 1))
            )
            depth = gauss(x, w[0], w[2]) * b[-2] + gauss(x, w[1], w[3]) * b[-1]
            values.extend(((f[late] - depth) < 0.95).sum(1))
        z = np.array(values)
        actual = design(p[late], w)[:, 5:] @ b[-2:]
        model.append(
            [
                width,
                len(z),
                np.sum(z == 0),
                np.sum(z < 3),
                np.min(z),
                np.median(z),
                np.sum(f[late] + actual < 0.95),
                *w,
                *b[-2:],
            ]
        )
    pd.DataFrame(
        model,
        columns="widthFactor trials missed fewer3 minimum median unshifted ph1 ph2 width1 width2 depth1 depth2".split(),
    ).to_csv("visibility_trials.csv", index=False)
    print(model)


if __name__ == "__main__":
    run()
