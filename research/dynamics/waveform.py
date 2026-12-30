"""Forced, signed timing response after partialling out low-frequency terms."""

from functools import lru_cache

import numpy as np
import pandas as pd

from obtain import D
from sample import getset


@lru_cache(maxsize=10000)
def coefficients(p, q, inner, nterms):
    # Equations 9–15 of Deck and Agol (2015), arXiv 1411.0004.
    assert p < q
    alpha = (p / q) ** (2 / 3)
    r = 1 - p / q if inner else q / p - 1.0
    n = 2048
    c = np.cos(2 * np.pi * np.arange(n) / n)
    d = 1 - 2 * alpha * c + alpha * alpha
    j = np.arange(1, nterms + 1)
    b = np.fft.rfft(d**-0.5).real[j] * 2 / n
    da = np.fft.rfft(alpha * (c - alpha) * d**-1.5).real[j] * 2 / n
    z = j * r
    if inner:
        num = -alpha * (
            j * (z * z + 3) * b + 2 * z * da - alpha * (j == 1) * (z * z + 2 * z + 3)
        )
    else:
        num = (
            j * (z * z + 3) * b
            + 2 * z * (da + b)
            - alpha**-2 * (j == 1) * (z * z - 2 * z + 3)
        )
    den = z * z * (z * z - 1)
    return np.divide(num, den, where=abs(den) > 1.0e-8, out=np.zeros(len(j))), max(
        2 if inner else 1, int(np.rint(1 / r))
    )


def basis(t, u, v, nterms=20):
    inner = u.p < v.p
    p, q = sorted([u.p, v.p])
    z, j = coefficients(p, q, inner, nterms)
    # At a transit of u its mean longitude is zero by convention.
    phi = (1 if not inner else -1) * 2 * np.pi * ((t - v.t0) / v.p % 1)
    fm = z * 1440 * u.p / (2 * np.pi * 332946 * u.ms)
    return phi, fm, j


def residual(Z, target):
    return target - Z @ np.linalg.lstsq(Z, target, rcond=1.0e-9)[0]


def scan(
    t,
    y,
    e,
    u,
    neighbors,
    others,
    cut=0.65,
    nterms=20,
    nuis=1,
    poly=1,
    blank=False,
    subset="full",
    omega=0,
):
    # The extra overlap mask uses linearly predicted times only.
    use = np.ones(len(t), bool)
    for q in others:
        dist = np.abs((t - q.t0 + q.p / 2) % q.p - q.p / 2)
        use &= dist > cut * (u.h + q.h)
    if subset == "early":
        use &= t < 865
    if subset == "late":
        use &= t >= 865
    t, y, e = t[use], y[use], e[use]
    if len(t) < (24 if subset == "full" else 12):
        return
    if not np.isfinite(u.ms) or u.ms <= 0:
        return
    T = np.column_stack([((t - 850) / 730) ** j for j in range(poly + 1)])
    F = []
    H = []
    V = []
    for v in neighbors:
        phi, z, j = basis(t, u, v, nterms)
        k = np.arange(1, len(z) + 1)
        if nuis:
            js = [j] if nuis == 1 else [j, j * 2]
            if nuis == 3:
                js += [
                    l
                    for l in range(1, 8)
                    if abs(l * u.p / v.p - round(l * u.p / v.p)) < 0.12
                ]
            for l in set(js):
                H.extend([np.cos(phi * l), np.sin(phi * l)])
                z[k == l] = 0
        if omega:
            phi = phi + omega
        S = np.outer(phi, k)
        A = np.sin(S) * z
        F.append(A.sum(axis=1))
        V.append((phi, z, j, np.cos(S) @ z))
    if H:
        T = np.column_stack([T, *H])
    F = np.column_stack(F)
    inv = 1 / np.maximum(e, np.median(e) * 0.5)
    Z = T * inv[:, None]
    if len(t) <= Z.shape[1] + len(neighbors) + 4:
        return
    W = F * inv[:, None]
    for i, v in enumerate(neighbors):
        N = np.column_stack((Z, np.delete(W, i, axis=1)))
        # Normalize columns before dropping columns with tiny singular values.
        N = N / np.maximum(1e-11, np.linalg.norm(N, axis=0))
        phi, z, j, c = V[i]
        R = residual(N, np.column_stack((W[:, i], inv * y, c * inv)))
        d, w, g = R.T
        dd = d @ d
        if dd < 1.0e-12:
            continue
        leverage = d * d / dd
        z1 = d @ w / dd
        eps = w - d * z1
        # Formal, residual and heteroscedastic errors. Do not shrink below formal.
        ns = len(y) - N.shape[1] - 1
        scale = max(1.0, np.linalg.norm(eps) / np.sqrt(ns))
        h = np.sqrt(np.sum(d * d * eps * eps) * len(t) / ns / dd)
        se = max(scale, h) / np.sqrt(dd)
        qscore = g @ w / np.sqrt(g @ g) / scale if np.linalg.norm(g) > 1e-9 else np.nan
        r = {
            "kic": u.kepid,
            "target": u.KOI,
            "perturber": v.KOI,
            "target_name": u.kepler_name,
            "name": v.kepler_name,
            "p": u.p,
            "q": v.p,
            "ratio": max(u.p / v.p, v.p / u.p),
            "inner": u.p < v.p,
            "mstar": u.ms,
            "radius": v.rp,
            "prior": v.prior,
            "old": u.old,
            "stable": u.stable,
            "H17": v.Hadden,
            "mref": v.Md,
            "robust": v.robust,
            "n": len(y),
            "tmin": min(t),
            "tmax": max(t),
            "j": j,
            "noncentral": 1 / np.sum(leverage**2),
            "per_earth": np.std(F[:, i]),
            "sensitivity": np.sqrt(dd),
            "m": z1,
            "se": se,
            "score": z1 / se,
            "quad": qscore,
            "scale": scale,
            "star_rotation": u.rot,
        }
        if blank:
            yield r, (t, y, inv, N, d, phi, z, v)
        else:
            yield r


def survey(tag="hol", **kw):
    b, obs = getset(tag)
    for k, g in b.groupby("kepid"):
        planets = list(g.sort_values("p").itertuples())
        for i, u in enumerate(planets):
            if str(u.KOI) not in obs:
                continue
            neighbors = [
                v
                for l, v in enumerate(planets)
                if abs(l - i) == 1 and 1.2 <= max(u.p / v.p, v.p / u.p) <= 3.5
            ]
            if not neighbors:
                continue
            t, y, e = obs[str(u.KOI)].T
            yield from scan(
                t, y, e, u, neighbors, [v for v in planets if v.KOI != u.KOI], **kw
            )


def table(tag):
    r = pd.DataFrame(survey(tag))
    r.to_csv(D / f"scores_{tag}.csv", index=False, float_format="%.11g")
    print(
        tag,
        len(r),
        r.kic.nunique(),
        "unique timings",
        r.drop_duplicates("target").n.sum(),
    )
    for name, g in [("all", r), ("no_prior", r[~r.old]), ("pert_only", r[~r.prior])]:
        print(
            name,
            len(g),
            g.kic.nunique(),
            "/ sign",
            sum(g.score > 0),
            "/ mean,med",
            g.score.mean(),
            g.score.median(),
            "/quad",
            g.quad.mean(),
        )
        print(
            g.nlargest(9, "score")[
                [
                    "target",
                    "perturber",
                    "name",
                    "n",
                    "m",
                    "se",
                    "score",
                    "quad",
                    "scale",
                    "mref",
                ]
            ]
            .round(3)
            .to_string(index=False)
        )
    print(
        "negative",
        r.nsmallest(4, "score")[
            ["target", "perturber", "name", "n", "m", "se", "score", "scale", "mref"]
        ]
        .round(3)
        .to_string(index=False),
    )


if __name__ == "__main__":
    for k in ["hol", "rowe"]:
        table(k)
