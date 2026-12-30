"""Test projected theory against independent integrations and real error patterns."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from sample import getset
from waveform import residual, scan

G = 0.0002959122082855911


def init(P, t0, m, e, w):
    # Heliocentric x is line of sight. All transits at true longitude zero.
    radius = (G * (m[1:] + m[0]) * (P / (2 * np.pi)) ** 2) ** (1 / 3)
    E = 2 * np.arctan2(-np.sqrt(1 - e) * np.sin(w / 2), np.sqrt(1 + e) * np.cos(w / 2))
    M = E - e * np.sin(E) - 2 * np.pi * t0 / P
    E = M.copy()
    for _ in range(10):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    z = radius * np.exp(1j * w)
    a = z * (np.cos(E) - e + 1j * np.sqrt(1 - e * e) * np.sin(E))
    v = (
        z
        * (-np.sin(E) + 1j * np.sqrt(1 - e * e) * np.cos(E))
        * 2
        * np.pi
        / P
        / (1 - e * np.cos(E))
    )
    b = np.column_stack([a.real, a.imag, v.real, v.imag])
    b = np.vstack([np.zeros(4), b])
    return (b - (m @ b) / sum(m)).ravel()


def simulate(P, epoch, m, span=800, e=(0, 0), w=(0, 0), tol=1.0e-12):
    P, epoch, m, e, w = map(np.asarray, [P, epoch, m, e, w])

    def gravity(t, y):
        b = y.reshape(3, 4)
        out = np.empty_like(b)
        out[:, :2] = b[:, 2:]
        d = b[None, :, :2] - b[:, None, :2]
        r2 = np.sum(d * d, axis=2) + np.eye(3)
        out[:, 2:] = np.einsum("ijk,ij->ik", d, (G * m[None, :]) * r2**-1.5)
        return out.ravel()

    def transit(index):
        def event(t, y):
            return y[4 * index + 1] - y[1]

        event.direction = 1
        return event

    solution = solve_ivp(
        gravity,
        (0, span),
        init(P, epoch, m, e, w),
        method="DOP853",
        rtol=tol,
        atol=0.001 * tol,
        events=[transit(1), transit(2)],
    )
    assert solution.success
    return solution.t_events


def evaluate(P, epoch, M, ms, e, w, span, tag):
    m = [ms, *list(np.array(M) / 332946)]
    tt = simulate(P, epoch, m, span, e, w)
    ps = [
        SimpleNamespace(
            p=a,
            t0=b,
            ms=ms,
            KOI=i,
            kepid=0,
            kepler_name="",
            prior=False,
            old=False,
            stable=False,
            Hadden=False,
            Md=0,
            robust=False,
            rot=0,
            h=0,
            rp=0,
        )
        for i, (a, b) in enumerate(zip(P, epoch))
    ]
    for i, t in enumerate(tt):
        u = ps[i]
        n = np.rint((t - u.t0) / u.p)
        A = np.polyfit(n, t, 1)
        lin = np.polyval(A, n)
        y = (t - lin) * 1440
        # Mimic fitting linear clocks from the observed transits for both planets.
        pp = []
        for l, seq in enumerate(tt):
            p, t0 = np.polyfit(np.rint((seq - ps[l].t0) / ps[l].p), seq, 1)
            pp.append(SimpleNamespace(**dict(vars(ps[l]), p=p, t0=t0)))
        row, parts = next(
            scan(lin, y, np.ones_like(t), pp[i], [pp[1 - i]], [], blank=True)
        )
        _, _, _, N, d, _, _, _ = parts
        mtrue = M[1 - i]
        a = residual(N, y)
        yield {
            "case": tag,
            "clock": i + 1,
            "p": P[0],
            "q": P[1],
            "ratio": P[1] / P[0],
            "n": len(t),
            "e1": e[0],
            "e2": e[1],
            "omega1": w[0],
            "omega2": w[1],
            "actual": mtrue,
            "fit": row["m"],
            "slope": row["m"] / mtrue,
            "corr": (d @ a) / np.linalg.norm(d) / np.linalg.norm(a),
            "rms_sec": 60 * np.std(a),
            "err_sec": 60 * np.std(a - d * mtrue),
        }


def run():
    rows = []
    for q in [9.77, 11.14, 12.43, 13.2, 14.5, 16.3, 19.8, 23.5]:
        rows += list(
            evaluate(
                [8.0, q],
                [2.71, 5.4],
                [0.1, 0.1],
                1.0,
                [0.0, 0.0],
                [0.0, 0.0],
                700.0,
                "weak",
            )
        )
        print(rows[-1], flush=True)
    b, _obs = getset()
    for pair, masses in [
        ([523.02, 523.01], [5.4, 13.5]),
        ([157.02, 157.03], [6.8, 6.7]),
        ([972.02, 972.01], [4.0, 10.0]),
        ([2007.01, 2007.02], [12.0, 12.0]),
        ([377.01, 377.02], [43.5, 29.9]),
    ]:
        s = b.set_index("KOI").loc[pair].sort_values("p")
        P = s.p.to_numpy()
        epoch = s.t0.to_numpy() % P
        for e, w in [
            ([0.0, 0.0], [0.0, 0.0]),
            ([0.02, 0.01], [2.5, 1.3]),
            ([0.03, 0.04], [1.2, 4.9]),
        ]:
            rows += list(
                evaluate(P, epoch, masses, s.ms.iloc[0], e, w, 1590.0, str(min(pair)))
            )
            print(rows[-1], flush=True)
    out = pd.DataFrame(rows)
    out.to_csv("dynamical_injections.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    run()
