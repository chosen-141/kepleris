"""Search for timing modulation in flux, retaining the individual observing windows."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from individual import DT, groups, mean_shape
from pulsator import whiten


def stack(rows):
    ids = np.repeat(np.arange(len(rows)), [len(r["x"]) for r in rows])
    epochs = np.array([r["n"] for r in rows])
    sig = np.array([r["sig"] for r in rows])

    def merge(col):
        return np.concatenate([r[col] for r in rows])

    return SimpleNamespace(
        N=len(rows),
        ids=ids,
        x=merge("x"),
        y=merge("r") / sig[ids],
        B=merge("B"),
        inv=merge("inv") / sig[ids],
        n=epochs,
        q=np.array([r["quarter"] for r in rows]),
    )


def flux(d, s, offset=0, limb=0.26, dt=DT):
    f = (
        -s[2]
        * mean_shape(
            d.x
            - (s[0] + s[1] * d.xx[d.ids] + np.broadcast_to(offset, d.N)[d.ids]) / 1440,
            s[3] / 24,
            s[4],
            limb,
            dt,
        )
        * d.inv
    )
    for b in d.B.T:
        f -= b * np.bincount(d.ids, weights=b * f)[d.ids]
    return f


def fit(d, u, amp, compact=False):
    d.xx = (d.n - np.median(d.n)) * u.p / 720
    s0 = [0.0, 0.0, amp, u.h * 24, 0.01 if compact else 0.1]
    bounds = (
        [-60, -60, 0.1 * amp, 1.25, 0.009999 if compact else 0.001],
        [60, 60, 3 * amp, 8, 0.010001 if compact else 0.47],
    )
    return least_squares(lambda s: d.y - flux(d, s), s0, bounds=bounds, max_nfev=180)


def screen(d, u, m, N=9999):
    x = m.x
    vel = flux(d, x, 0.5) - flux(d, x, -0.5)
    info = np.bincount(d.ids, weights=vel**2)
    ix = info > 1.0e-6
    B = np.column_stack([np.ones(d.N), d.xx])
    a = np.sqrt(info[ix])
    y = np.bincount(d.ids, weights=vel * m.fun)[ix] / a
    Z = np.linalg.qr(B[ix] * a[:, None])[0]
    y -= Z @ (Z.T @ y)
    n = d.n[ix]
    nu = np.arange(1.5, np.ptp(n) / 2, 0.125) / np.ptp(n)
    phi = np.outer(n, nu) * 2 * np.pi
    S = np.sin(phi) * a[:, None]
    S -= Z @ (Z.T @ S)
    C = np.cos(phi) * a[:, None]
    C -= Z @ (Z.T @ C)
    C -= S * np.sum(S * C, axis=0) / np.sum(S * S, axis=0)
    S /= np.linalg.norm(S, axis=0)
    C /= np.linalg.norm(C, axis=0)

    def power(v):
        return (v @ S) ** 2 + (v @ C) ** 2

    chi = power(y)
    k = np.argmax(chi)
    q = d.q[ix]
    uniq, _b = np.unique(q, return_inverse=True)
    P = (q[:, None] == uniq[None, :]) * y[:, None]
    rng = np.random.default_rng(912)
    signs = rng.choice([-1, 1], size=(N, len(uniq)))
    maxsim = np.zeros(N)
    for start in range(0, N, 500):
        j = slice(start, start + 500)
        maxsim[j] = np.max(
            (signs[j] @ (P.T @ S)) ** 2 + (signs[j] @ (P.T @ C)) ** 2, axis=1
        )
    tab = {
        "estimate_min": 1.0 / np.sqrt(np.sum(info) / 2),
        "N": d.N,
        "frequencies": len(nu),
        "best_days": u.p / nu[k],
        "linear_chisq": chi[k],
        "quarter_reps": N,
        "exceed": sum(maxsim >= chi[k] - 1e-8),
        "p_max": (1 + sum(maxsim >= chi[k] - 1e-8)) / (1 + N),
    }
    return tab, nu[k]


def sparse(d, u, m, frequency, amin, amax, extra=False):
    # Fit a photometric sinusoidal shift to the selected test frequency and phase.
    phi = 2 * np.pi * d.n * frequency
    S = np.column_stack((np.sin(phi), np.cos(phi)))
    bounds = (
        [-60, -60, 0.15 * m.x[2], 1.0, 0.009999 if extra else 0.001, -amax, -amax],
        [60, 60, 4 * m.x[2], 9.0, 0.010001 if extra else 0.47, amax, amax],
    )

    def fitstart(pair):
        def error(x):
            return d.y - flux(d, x[:5], S @ x[5:])

        return least_squares(error, [*m.x, *pair], bounds=bounds, max_nfev=150)

    starts = [(0.0, 0.0), (amin, 0.0), (-amin, 0.0), (0.0, amin), (0.0, -amin)]
    r = min([fitstart(st) for st in starts], key=lambda fit: fit.cost)
    J = r.jac
    A = np.linalg.pinv(J.T @ J)
    G = np.column_stack([np.bincount(d.ids, weights=r.fun * v) for v in J.T])
    V = A @ (G.T @ G) @ A * d.N / (d.N - 7)
    e = np.sqrt(np.maximum(0, np.diag(V)))
    return {
        "orbital_period": u.p,
        "days": u.p / frequency,
        "amp": np.linalg.norm(r.x[5:]),
        "A": r.x[5],
        "A_err": e[5],
        "B": r.x[6],
        "B_err": e[6],
        "delta_chi2": 2 * (m.cost - r.cost),
        "depth": r.x[2],
        "duration": r.x[3],
        "ingress": r.x[4],
    }


def evaluate():
    out = []
    checks = []
    for kic in [11013201, 11069176]:
        data = whiten(kic)
        for i, u in enumerate(data[-1]):
            v = data[-1][1 - i]
            f = (
                abs(5 / max(u.p, v.p) - 3 / min(u.p, v.p))
                if kic == 11013201
                else abs(4 / max(u.p, v.p) - 3 / min(u.p, v.p))
            )
            amp = [370, 38][i] if kic == 11013201 else 190
            rows = groups(data, u)
            d = stack(rows)
            for compact in [False, True] if u.KOI == 972.02 else [False]:
                m = fit(d, u, amp, compact)
                summary, best = screen(d, u, m)
                summary.update(
                    koi=u.KOI,
                    compact=compact,
                    chi2=2 * m.cost,
                    depth=m.x[2],
                    duration=m.x[3],
                    ingress=m.x[4],
                )
                print(summary, flush=True)
                out.append(summary)
                for tag, g in [
                    ("peak", best),
                    ("beat", f * u.p),
                    (
                        "second_neighbor_harmonic",
                        abs(2 * u.p / v.p - round(2 * u.p / v.p)),
                    ),
                ]:
                    r = sparse(
                        d, u, m, g, 12.0, 45.0 if u.KOI == 972.01 else 85.0, compact
                    )
                    r.update(koi=u.KOI, compact=compact, test=tag)
                    print(
                        tag, round(r["amp"], 2), round(r["delta_chi2"], 2), flush=True
                    )
                    checks.append(r)
    pd.DataFrame(out).to_csv("flux_timing.csv", index=False, float_format="%.9g")
    pd.DataFrame(checks).to_csv(
        "flux_alternatives.csv", index=False, float_format="%.9g"
    )


if __name__ == "__main__":
    evaluate()
