"""Project the independent Gaia NSS sky orbit onto a possible light-time signal."""

from nss import C, data
from search import fit, rss
import numpy as np, pandas as pd

ORIGIN = 57388.5  # Gaia DR3 reference J2016.0 epoch, JD minus 2400000
target = 11295026


def sky():
    G = pd.read_csv(C / "two_body_orbit")
    return (
        G[G.period > 100]
        .merge(data().reset_index(), on="source_id", suffixes=("", "_single"))
        .set_index("kepid")
    )


def geometry(o):
    a, b, f, g = (o[k + "_thiele_innes"] for k in "abfg")
    mat = np.array([[a, f], [b, g]])
    U, S, V = np.linalg.svd(mat)
    # The unobserved radial coordinate has coefficients along the foreshortened axis.
    i = np.arccos(np.linalg.det(mat) / S[0] ** 2)
    cs = V[-1] * np.sign(V[-1, 1])
    return S[0], i, cs


def shape(t, o):
    semimajor, incl, cs = geometry(o)
    M = (t - ORIGIN - o.t_periastron) * (2 * np.pi / o.period)
    e = o.eccentricity
    E = M
    for _ in range(10):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return (np.cos(E) - e) * cs[0] + np.sqrt(1 - e**2) * np.sin(E) * cs[1]


def regress(t, y, g, order=1):
    X = np.vander((t - t.mean()) / 365, order + 1, increasing=True)
    Y = y - X @ fit(X, y)
    h = g - X @ fit(X, g)
    amps = h @ Y / (h @ h)
    r = Y - h[:, None] * amps
    corr = (h @ Y) / np.sqrt(rss(Y) * (h @ h))
    return amps, corr, r, Y, h


def scores(D, o):
    t, z, p, s, e = D.T
    y = np.column_stack([z, p, s, (p + s) / 2, (p - s) / 2])
    g = shape(t, o)
    calc = 499.005 * geometry(o)[0] / o.parallax * np.sin(geometry(o)[1])
    r = regress(t, y, g)
    print(
        "geometry",
        geometry(o),
        "expected",
        round(calc, 2),
        "corr",
        r[1].round(3),
        "amp",
        r[0].round(1),
        "No signal RMS",
        np.std(r[-2], axis=0).round(2),
        "residual",
        np.std(r[2], axis=0).round(2),
    )
    print(
        "train",
        regress(t[t < 56010], y[t < 56010], g[t < 56010])[0].round(2),
        "test",
        regress(t[t >= 56010], y[t >= 56010], g[t >= 56010])[0].round(2),
    )
    print("quadratic", regress(t, y, g, 2)[0].round(1), regress(t, y, g, 2)[1].round(3))
    H = np.column_stack([np.ones(len(t)), (t - t.mean()) / 365, y[:, -1]])
    z = y[:, 0] - H @ fit(H, y[:, 0])
    h = g - H @ fit(H, g)
    print("partial", h @ z / (h @ h), np.corrcoef(h, z)[0, 1])


if __name__ == "__main__":
    for k, o in sky().iterrows():
        print(k, o["period"])
        D = np.load(C / f"b{k}.npy")
        if len(D):
            scores(D, o)
