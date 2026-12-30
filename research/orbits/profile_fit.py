"""Frozen Kepler transit templates tested using TESS and Kepler short cadence."""

from dataclasses import dataclass

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
from scipy.optimize import minimize_scalar

from collect import K2, ROOT, D, K, O, pd


@dataclass
class Train:
    kic: int
    t0: float
    p: float
    h: float
    ingress: float
    depth: float
    code: str

    def off(self, t):
        return t - self.t0 - self.p * np.rint((t - self.t0) / self.p)


a, b = [
    Train(K, r.t_mid, r.period, r.duration_h / 24, r.ingress, r.depth, f"{r.koi}")
    for r in pd.read_csv(ROOT / "frozen.csv").query("method=='main'").itertuples()
    if r.koi < 973
]
c = Train(K2, 137.298740, 7.34373964, 1.1784 / 24, 0.10, 574.4, "1170.01")
modes = (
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
exp = {"LC": 29.4244 / 1440, "SC": 29.4244 / 43200, "TESS": 2 / 1440}


def trap(t, p, d):
    x = 0.5 * p.h - abs(t)
    w = p.h * p.ingress

    def I(y):
        return np.clip(y, 0, w) ** 2 / (2 * w) + np.maximum(y - w, 0)

    return (I(x + d / 2) - I(x - d / 2)) / d


def outside(t, k):
    return (
        (abs(a.off(t)) > 0.19) & (abs(b.off(t)) > 0.19)
        if k == K
        else abs(c.off(t)) > 0.09
    )


def robust(y):
    return np.median(abs(y - np.median(y))) * 1.4826


def detrend(t, y, e, k, method="main", extra=None, blind=False):
    ok = outside(t, k) & (abs(y) < (6000 if k == K else max(6000, 6 * robust(y))))
    if blind:
        ok = (abs(a.off(t)) > 0.19) & (abs(y) < 6000)
    if extra is not None:
        ok &= extra
    # Bin outside data onto a regular background grid
    w = 0.12 if k == K else 0.07
    bins = np.floor((t - t[0]) / w).astype(int)
    z = pd.Series(y[ok]).groupby(bins[ok]).median()
    s = median_filter(z.values, size=13 if k == K else 9, mode="nearest")
    base = np.interp(bins + 0.5, z.index.values + 0.5, s)
    y = y - base
    m = np.zeros_like(t)
    if k == K:
        for ix in np.array_split(
            np.arange(len(t)),
            max(1, round(np.ptp(t) / (14 if method == "main" else 22))),
        ):
            x = t[ix] - np.mean(t[ix])
            v = y[ix]
            angle = 2 * np.pi * x[:, None] * modes[: 24 if method == "main" else 14]
            A = np.column_stack([np.sin(angle), np.cos(angle)])
            drift = 12 if method == "main" else 6
            B = np.column_stack(
                [
                    np.ones_like(x),
                    x,
                    A,
                    A[:, :drift] * x[:, None],
                    A[:, angle.shape[1] : angle.shape[1] + drift] * x[:, None],
                ]
            )
            mask = ok[ix]
            for j in range(3):
                U = B[mask]
                if len(U) < B.shape[1] * 2:
                    break
                sol = np.linalg.solve(U.T @ U, U.T @ v[mask])
                m[ix] = B @ sol
                err = v - m[ix]
                mask &= abs(err) < 6 * robust(err[mask])
    r = y - m
    return r, robust(r[ok])


def gather(method="main", inject=0):
    rows = []
    groups = {}
    for f in sorted(D.glob("*.fits")) + sorted(O.glob("kplr011013201*llc.fits")):
        if not (f.name.startswith("tess") or f.name.startswith("kplr")):
            continue
        tag = (
            "TESS" if f.name.startswith("tess") else ("SC" if "slc" in f.name else "LC")
        )
        with fits.open(f) as h:
            u = h[0].header
            tic = int(u["TICID"]) if tag == "TESS" else None
            k = K if tic == 48031665 else K2 if tic is not None else int(u["KEPLERID"])
            if k not in (K, K2):
                continue
            q = u["SECTOR"] if tic else u["QUARTER"]
            v = h[1].data
            t = v.TIME.astype(float) + (2167 if tic else 0)
            key = "PDCSAP_FLUX" if method == "main" else "SAP_FLUX"
            y, e = [v[x].astype(float) for x in (key, key + "_ERR")]
            ok = (
                np.isfinite(t + y + e)
                & (e > 0)
                & (v["QUALITY" if tic else "SAP_QUALITY"] == 0)
            )
            t, y, e = t[ok], y[ok], e[ok]
            med = np.median(y)
            y = 1e6 * (y / med - 1)
            e = e / med * 1e6
            if inject and k == K:
                y -= inject * trap(b.off(t), b, exp[tag])
            r, s = detrend(t, y, e, k, method)
            keep = abs(r) < max(6 * s, 1000)
            groups.setdefault((k, tag), []).append(
                np.column_stack(
                    [t[keep], r[keep], np.full(keep.sum(), s), np.full(keep.sum(), q)]
                )
            )
            rows.append(
                [f.name, k, tag, q, len(ok), len(t), keep.sum(), np.median(e), s]
            )
    if method == "main" and not inject:
        pd.DataFrame(
            rows,
            columns=[
                "file",
                "kic",
                "cadence",
                "q",
                "total",
                "quality_clean",
                "retained",
                "photon_ppm",
                "scatter_ppm",
            ],
        ).to_csv("products.csv", index=False, float_format="%.6g")
    for (k, tag), v in groups.items():
        arr = np.vstack(v)
        np.save(D / f"{k}{tag}{method}{inject}.npy", arr[arr[:, 0].argsort()])


def series(p, tag, method="main", inject=0):
    return np.load(D / f"{p.kic}{tag}{method}{inject}.npy").T


def events(data, p, tag, offset=0, width=None, accept=False):
    t, y, s, q = data
    dt = exp[tag]
    num = np.arange(
        np.floor((t[0] - p.t0 - offset) / p.p),
        np.ceil((t[-1] - p.t0 - offset) / p.p) + 1,
        dtype=int,
    )
    width = width or (0.48 if p.kic == K else 0.25)
    for n in num:
        tc = p.t0 + n * p.p + offset
        i, j = np.searchsorted(t, [tc - width, tc + width])
        if j - i < 0.65 * 2 * width / dt:
            continue
        keep = np.ones(j - i, dtype=bool)
        for other in [a, b, c]:
            if other.kic != p.kic:
                continue
            if (offset != 0 or p != other) and not (accept and p.code == other.code):
                keep &= abs(other.off(t[i:j])) > (0.19 if p.kic == K else 0.09)
        ix = np.arange(i, j)[keep]
        x = t[ix] - tc
        if (
            min(sum(x < -0.65 * p.h), sum(x > 0.65 * p.h)) < 0.32 * width / dt
            or sum(abs(x) < 0.5 * p.h) < 0.63 * p.h / dt
        ):
            continue
        if p.kic == K and sum(abs(x) < 0.65 * p.h) < 0.89 * p.h / dt:
            continue
        w = 1 / s[ix]
        A = np.stack([np.ones_like(x), x], axis=1) * w[:, None]
        Q = np.linalg.qr(A, mode="reduced")[0]
        v = y[ix] * w
        yield (n, tc, int(np.median(q[ix])), x, w, Q, v - Q @ (Q.T @ v))


def model(ev, p, tag, dt=0):
    _n, _tc, _q, x, w, Q, Y = ev
    z = -trap(x - dt / 1440, p, exp[tag]) * w
    z -= Q @ (Q.T @ z)
    return z @ Y, z @ z


def evaluate(E, p, tag, dt=0):
    xy, xx = np.sum([model(e, p, tag, dt) for e in E], axis=0)
    return xy / xx, xx**-0.5, xy**2 / xx


def profile(E, p, tag):
    def opt(dt):
        return -evaluate(E, p, tag, dt)[2]

    res = minimize_scalar(opt, method="bounded", bounds=(-48, 48))
    dt = res.x
    amp, se, gain = evaluate(E, p, tag, dt)
    curvature = (opt(dt + 2) + opt(dt - 2) - 2 * res.fun) / 8
    return amp, se, dt, max(0.0001, curvature) ** -0.5, gain


if __name__ == "__main__":
    gather()
    for p in (a, b, c):
        for tag in exp:
            data = series(p, tag)
            E = list(events(data, p, tag))
            print(
                p.code, tag, len(E), evaluate(E, p, tag), profile(E, p, tag), flush=True
            )
