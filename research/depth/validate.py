"""Held-out V score and leave-season sensitivity. Flux scale set within band."""

from model import *
from scipy.stats import norm
from types import SimpleNamespace


def info(row):
    return SimpleNamespace(
        name=row.name, E=catalog().loc[row.name].E, P=catalog().loc[row.name].P
    )


def basis(p, t, h):
    x = design(p, h)
    # static shape and linear drift in the mean, plus first-order shifts
    a, c, w, v = h
    u = (t - 7800) / 4500
    der = np.column_stack(
        [
            x[:, i + 5] * (((p - b + 0.5) % 1 - 0.5) / q)
            for i, (b, q) in enumerate([(a, w), (c, v)])
        ]
    )
    return np.column_stack((x, der, u, u * 2 * der[:, 0], u * 2 * der[:, 1])), x[
        :, 5:7
    ] * u[:, None]


def regress(x, g, y, t, B=0, seed=21):
    # residualise the held-out prediction against nuisance template
    a = np.linalg.pinv(x)
    u = g - x @ (a @ g)
    u2 = u @ u
    if u2 < 1e-12:
        raise ValueError("no leverage")
    y0 = y - x @ (a @ y)
    effect = (u @ y0) / u2
    h = (x * a.T).sum(1)
    r = y0 - u * effect

    def group(v):
        idx = np.unique(np.floor(t), return_inverse=True)[1]
        return np.bincount(idx, u * v / u2)

    score = group(r / np.maximum(1 - h - u * u / u2, 0.03))
    se = np.linalg.norm(score)
    result = [effect, se, effect / se]
    if B:
        s = group(y0 / np.sqrt(np.maximum(1 - h, 0.03)))
        rng = np.random.default_rng(seed)
        exceed = 0
        for k in range(0, B, 1000):
            signs = (
                rng.integers(0, 2, (min(B - k, 1000), len(s)), dtype=np.int8) * 2 - 1
            )
            exceed += np.count_nonzero(signs @ s >= effect)
        result.extend(
            [
                (1 + exceed) / (1 + B),
                np.max(h + u * u / u2),
                np.max(abs(s)) / np.linalg.norm(s),
            ]
        )
    return result


def measurement(r, band, B=0):
    t, p, f, s = phot(info(r), band)
    h = [r.ph1, r.ph2, r.width, r.width2]
    X, D = basis(p, t, h)
    g = D @ np.array([r.dd1, r.dd2])
    main = regress(X, g, f, t, B)
    u = (t - 7800) / 4500
    extended = regress(np.column_stack((X, u[:, None] * X[:, 1:5], u**2)), g, f, t)
    year = np.floor((t - 5100) / 365.25)
    deletes = []
    for yr in np.unique(year):
        j = year != yr
        deletes.append(regress(X[j], g[j], f[j], t[j])[0])
    indiv = []
    for j in (0, 1):
        indiv += regress(np.column_stack((X, D[:, 1 - j])), D[:, j], f, t)[:2]
    return [
        r.name,
        band,
        len(t),
        len(np.unique(year)),
        *main,
        *extended,
        min(deletes),
        max(deletes),
        *indiv,
    ]


def run():
    d = pd.read_csv("targets.csv")
    rows = []
    for r in d.itertuples(index=False):
        for band in ["4I", "4V"]:
            rows.append(measurement(r, band, 19999 if band == "4V" else 999))
    z = pd.DataFrame(
        rows,
        columns="name band n years scale error z pNight maxLeverage maxShare flexible flexError flexZ omitMin omitMax change1 err1 change2 err2".split(),
    )
    z["known"] = z.name.map(d.set_index("name").known)
    z["both"] = z.change1 * z.change2 > 0
    z["strict"] = (
        (z.scale > 0)
        & (z.z >= 3)
        & (z.pNight <= 0.05 / 47)
        & (z.omitMin > 0)
        & (z.flexible > 0)
        & z.both
    )
    z.to_csv("validation.csv", index=False, float_format="%.7g")
    v = z[(z.band == "4V") & ~z.known]
    print(
        v[["name", "n", "scale", "z", "pNight", "flexZ", "omitMin", "both", "strict"]]
        .round(4)
        .to_string(index=False)
    )
    print(z.groupby(["known", "band"]).strict.sum())


if __name__ == "__main__":
    run()
