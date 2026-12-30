"""Out-of-event oscillation model and cadence-integrated transit fit for KIC 11013201."""

import numpy as np

from photometry import baseline, catalog, near, raw
from waveform import residual

# Approximate frequencies of published short-cadence peaks from Myers+2021 Table 3, microhertz.
myers = (
    np.array(
        [
            386.762,
            323.754,
            464.627,
            432.267,
            359.95,
            643.254,
            551.696,
            489.08,
            17.11,
            448.24,
            669.21,
            499.83,
            445.49,
            391.45,
            594.31,
            393.82,
            556.52,
            466.46,
            582.10,
            521.15,
            309.82,
            487.36,
            510.81,
            662.57,
        ]
    )
    * 0.0864
)


def segment(t, q, days):
    for k in np.unique(q):
        j = np.where(q == k)[0]
        yield from np.array_split(j, max(1, round(np.ptp(t[j]) / days)))


def oscillate(t, y, q, o, days=24, n=14, drift=6, method="intrinsic", p=None):
    model = np.zeros_like(y)
    first = np.zeros_like(y)
    f = myers[:n]
    if method == "alias":
        f = abs(f - 48.939098)
        f[8] = myers[8]
    if p is not None:
        f = p[:n]
    for j in segment(t, q, days):
        x = t[j] - np.mean(t[j])
        z = y[j]
        ang = np.outer(x, f) * 2 * np.pi
        b = np.column_stack([np.cos(ang), np.sin(ang)])
        a = np.column_stack(
            [b, b[:, np.r_[0:drift, n : n + drift]] * x[:, None], x, np.ones_like(x)]
        )
        keep = o[j] & (abs(z) < 1800)
        for i in range(3):
            v = np.linalg.lstsq(a[keep], z[keep], rcond=1.0e-6)[0]
            e = z - a @ v
            s = np.median(abs(e[keep])) * 1.4826
            keep &= abs(e) < max(6 * s, 120)
        model[j] = a[:, :-2] @ v[:-2]
        idx = [0, n] + ([2 * n, 2 * n + drift] if drift else [])
        first[j] = a[:, idx] @ v[idx]
    return model, first


def whiten(kic=11013201, source="PDCSAP_FLUX", cad="llc", **kwargs):
    t, y, e, q, c = raw(kic, source, cad)
    ps = catalog(kic)
    z, o = baseline(t, y, q, ps, 1 if cad == "llc" else 30)
    if kic == 11013201:
        model, m1 = oscillate(t, z, q, o, **kwargs)
    else:
        model = m1 = np.zeros_like(t)
    return t, z, model, m1, e, q, c, o, ps


def profile(t, h, ing=0.1, exp=29.4244 / 1440):
    # Analytic convolution of a unit trapezoid with a finite boxcar exposure.
    u = h / 2 - abs(t)
    d = h * ing
    a, b = u + exp / 2, u - exp / 2

    def part(x):
        z = np.clip(x, 0, d)
        return z * z / (2 * d) + np.maximum(0, x - d)

    return (part(a) - part(b)) / exp


def mask(t, u, others):
    return ~np.any([abs(near(t, p)) < 0.75 * (u.h + p.h) for p in others], axis=0)


def local(t, u, p, xx=0.60, dt=29.4244 / 1440):
    valid = mask(t, u, p)
    n = np.rint((t - u.t0) / u.p).astype(int)
    r = t - (u.t0 + u.p * n)
    candidates = np.where((abs(r) < xx) & valid)[0]
    for j in np.split(candidates, np.where(np.diff(n[candidates]) != 0)[0] + 1):
        if len(j) < 10 or sum(abs(r[j]) < u.h * 0.44) < min(5, 0.45 * u.h / dt):
            continue
        x = r[j]
        if min(sum(x < -0.14), sum(x > 0.14)) < 5:
            continue
        if min(np.min(abs(x - 0.445 * u.h)), np.min(abs(x + 0.445 * u.h))) > dt:
            continue
        yield n[j[0]], j, x


def depth(x, y, h, ing=0.1, exp=29.4244 / 1440):
    P = profile(x, h, ing, exp)
    U = np.column_stack([np.ones_like(x), x])
    a = residual(U, P)
    return -a @ y / (a @ a)


def run(data, cad="llc"):
    t, y, m, m1, _e, _q, _c, o, ps = data
    dt = 29.4244 / 1440 / (30 if cad == "slc" else 1)
    print(
        cad,
        len(y),
        "ppm",
        np.std(y[o]),
        np.std((y - m)[o]),
        np.median(abs((y - m)[o])) * 1.4826,
    )
    for u in ps:
        others = [p for p in ps if p.KOI != u.KOI]
        z = np.column_stack([y, y - m, m, m1])
        values = [depth(x, z[j], u.h, exp=dt) for _, j, x in local(t, u, others, dt=dt)]
        print(
            u.KOI,
            len(values),
            np.mean(values, axis=0).round(2),
            (np.std(values, axis=0) / np.sqrt(len(values))).round(2),
        )
    return data


if __name__ == "__main__":
    for k in [
        {},
        {"n": 3, "drift": 3},
        {"n": 24, "drift": 12, "days": 18},
        {"n": 14, "drift": 12, "days": 11, "method": "alias"},
    ]:
        data = run(whiten(**k))
