"""Per-transit clocks. Global shape fits absorb local baselines analytically."""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares, minimize_scalar
from scipy.stats import pearsonr, spearmanr

from pulsator import local, profile, whiten
from sample import getset
from waveform import residual, scan

DT = 29.4244 / 1440


def mean_shape(x, h, ing, limb, dt):
    # Approximate linear limb darkening; multiply the integrated edge by a smooth chord envelope.
    mu = np.sqrt(np.maximum(0.04, 1 - (2 * x / h) ** 2))
    return profile(x, h, ing, dt) * (1 - limb * (1 - mu))


def groups(data, u, dt=DT, degree=1, win=0.6):
    t, y, m, m1, e, q, _c, _o, ps = data
    others = [p for p in ps if p.KOI != u.KOI]
    rows = []
    for n, j, x in local(t, u, others, xx=win, dt=dt):
        if max(np.min(abs(x - 0.445 * u.h)), np.min(abs(x + 0.445 * u.h))) > max(
            1.5 * dt, 6 / 1440
        ):
            continue
        if min(sum(x < -0.14), sum(x > 0.14)) < min(8, 0.10 / dt):
            continue
        z = np.column_stack((y[j], m[j], m1[j]))
        inv = np.median(e[j]) / e[j]
        X = np.column_stack([x**k for k in range(degree + 1)]) * inv[:, None]
        B = np.linalg.qr(X)[0]
        mat = residual(B, z * inv[:, None])
        r = mat[:, 0] - mat[:, 1]
        rout = r[abs(x) > 0.75 * u.h]
        scat = np.median(abs(rout - np.median(rout))) * 1.4826
        sig = max(scat, np.median(e[j]))
        rows.append(
            {
                "n": n,
                "t": u.t0 + u.p * n,
                "j": j,
                "x": x,
                "y": z,
                "inv": inv,
                "B": B,
                "r": r,
                "mat": mat,
                "sig": sig,
                "quarter": q[j[0]],
            }
        )
    return rows


def globalfit(rows, u, amp0=370, dt=DT, limb=0.26):
    x = np.concatenate([r["x"] for r in rows])
    ids = np.repeat(np.arange(len(rows)), [len(r["x"]) for r in rows])
    ns = np.array([r["n"] for r in rows])
    nref = int(np.round(np.median(ns)))
    off = (ns - nref) * u.p / 720
    inv = np.concatenate([r["inv"] for r in rows])
    B = np.concatenate([r["B"] for r in rows])
    wt = 1 / np.array([r["sig"] for r in rows])
    y = np.concatenate([r["r"] for r in rows])

    def error(params):
        tau, slope, h, ing, amp = params
        d = x - (tau + slope * off[ids]) / 1440
        f = amp * mean_shape(d, h / 24, ing, limb, dt) * inv
        for b in B.T:
            f -= b * np.bincount(ids, weights=b * f)[ids]
        return (y + f) * wt[ids]

    out = least_squares(
        error,
        [0, 0, u.h * 24, 0.1, amp0],
        bounds=([-45, -45, 1.5, 0.003, 0.05 * amp0], [45, 45, 8.0, 0.48, 3 * amp0]),
        max_nfev=100,
    )
    s = out.x
    # Event-cluster sandwich with corrections. Includes cross-covariances of shape and clock.
    J = out.jac
    A = np.linalg.pinv(J.T @ J)
    G = np.array([np.bincount(ids, weights=v * out.fun) for v in J.T])
    V = A @ (G @ G.T) @ A * len(rows) / (len(rows) - 5)
    var = np.sqrt(np.maximum(0, np.diag(V)))
    row = {
        "koi": u.KOI,
        "n": len(rows),
        "mid_n": nref,
        "t_mid": u.t0 + u.p * nref + s[0] / 1440,
        "t_se_min": var[0],
        "period": u.p + s[1] / 1440 * u.p / 720,
        "p_se_s": var[1] * 60 * u.p / 720,
        "duration_h": s[2],
        "duration_se": var[2],
        "ingress": s[3],
        "ingress_se": var[3],
        "depth": s[4],
        "depth_se": var[4],
        "chi_red": out.fun @ out.fun / (len(x) - len(rows) * B.shape[1] - len(s)),
    }
    return row


def clock(u, rows, s, dt=DT, limb=0.26, produce=True):
    out = []
    h = s["duration_h"] / 24
    ing = s["ingress"]
    for t in rows:
        n, x, B, inv, L = t["n"], t["x"], t["B"], t["inv"], t["mat"]

        def shape(shift, x=x, inv=inv, B=B):
            z = mean_shape(x - shift / 1440, h, ing, limb, dt) * inv
            return -s["depth"] * (z - B @ (B.T @ z))

        tr = (s["t_mid"] + (n - s["mid_n"]) * s["period"] - t["t"]) * 1440

        def judge(a, z):
            r = z - shape(a)
            return r @ r

        z = shape(tr)
        dz = (shape(tr + 0.1) - shape(tr - 0.1)) / 0.2
        Sigma = t["sig"] / np.linalg.norm(dz)
        obs = np.column_stack([L[:, 0], L[:, 0] - L[:, 1], z + L[:, 1], z + L[:, 2]])
        est = (dz @ (obs - z[:, None])) / (dz @ dz)
        c = {
            "koi": u.KOI,
            "quarter": int(t["quarter"]),
            "epoch": n,
            "bkjd": t["t"],
            "linear_min": tr,
            "depth": z @ t["r"] / (z @ z) * s["depth"],
            "sigma_ppm": t["sig"],
            "se_min": Sigma,
        }
        keys = ["raw", "clean", "synthetic", "principal"]
        for i, k in enumerate(keys):
            c[k + "_lin"] = est[i]
            if not produce:
                continue
            Z = obs[:, i]
            grid = np.arange(-72.0, 73.0, 3.0)
            a = grid[np.argmin([judge(a + tr, Z) for a in grid])]
            best = minimize_scalar(
                judge, args=(Z,), bounds=(tr + a - 3, tr + a + 3), method="bounded"
            )
            c[k + "_fit"] = best.x - tr
        out.append(c)
    return pd.DataFrame(out)


def response(df, u, v, col, catalogue=False):
    t = df.bkjd.to_numpy()
    y = df[col].to_numpy()
    e = df.se_min.to_numpy()
    t = t + df.linear_min.to_numpy() / 1440
    out = next(scan(t, y, e, u, [v], [v], cut=0.65, blank=True))
    row, (t, y, inv, N, _d, phi, _z, _) = out
    S = np.column_stack((np.sin(phi * 2), np.cos(phi * 2)))
    A = residual(N, S * inv[:, None])
    w = residual(N, inv * y)
    b = np.linalg.lstsq(A, w, rcond=None)[0]
    a = w - A @ b
    cov = np.linalg.inv(A.T @ A) * max(1, np.sum(a * a) / (len(a) - N.shape[1] - 2))
    return {
        "series": col,
        "n": len(w),
        "sine_min": b[0],
        "cos_min": b[1],
        "sig_sin": np.sqrt(cov[0, 0]),
        "sig_cos": np.sqrt(cov[1, 1]),
        "dchi2": np.linalg.norm(A @ b) ** 2,
        "m": row["m"],
        "se": row["se"],
        "score": row["score"],
        "scale": row["scale"],
    }


def match(data, u, v, produce=True, degree=1, win=0.6, dt=DT, limb=0.26, amp0=370):
    rows = groups(data, u, dt, degree, win)
    fit = globalfit(rows, u, amp0, dt, limb=limb)
    table = clock(u, rows, fit, dt, limb=limb, produce=produce)
    return rows, fit, table


def catalogs(u, v):
    for tag in ["hol", "rowe"]:
        _b, obs = getset(tag)
        t, y, e = obs[str(u.KOI)].T
        n = np.rint((t - u.t0) / u.p).astype(int)
        yield (
            tag,
            pd.DataFrame(
                {"epoch": n, "bkjd": t, "observed": y, "se_min": e, "linear_min": 0}
            ),
        )


def audit(df, u, v, produce=True):
    tests = []
    matches = []
    for tag, d in catalogs(u, v):
        r = response(d, u, v, "observed")
        r["series"] = tag
        tests.append(r)
        joint = df.merge(
            d[["epoch", "observed", "se_min"]], on="epoch", suffixes=("", "_cat")
        )
        t = joint.bkjd.to_numpy()
        N = np.column_stack((np.ones_like(t), t - t.mean()))
        res = residual(N, joint.observed.to_numpy())
        for name in ["synthetic", "principal", "raw", "clean"]:
            for col in ["_lin", "_fit"] if produce else ["_lin"]:
                a = residual(N, joint[name + col].to_numpy())
                beta = a @ res / (a @ a)
                matches.append(
                    {
                        "timings": tag,
                        "test": name + col,
                        "shared": len(a),
                        "correlation": pearsonr(res, a).statistic,
                        "rho": spearmanr(res, a).statistic,
                        "beta": beta,
                        "rms_before": np.std(res),
                        "rms_after": np.std(res - a),
                    }
                )
    keys = ["raw", "clean", "synthetic", "principal"]
    for k in keys:
        for s in ["_lin", "_fit"] if produce else ["_lin"]:
            tests.append(response(df, u, v, k + s))
    return pd.DataFrame(tests), pd.DataFrame(matches)


def explain():
    data = whiten()
    u, v = data[-1]
    _rows, s, x = match(data, u, v)
    print(s)
    x.to_csv("koi972_clock.csv", index=False, float_format="%.11g")
    tests, matches = audit(x, u, v)
    print(tests.round(2).to_string(index=False))
    print(matches.round(2).to_string(index=False))
    tests.to_csv("koi972_response.csv", index=False, float_format="%.7g")
    matches.to_csv("koi972_shared.csv", index=False, float_format="%.7g")
    _rows2, s2, _x2 = match(data, v, u, produce=False, amp0=38)
    print(s2)


if __name__ == "__main__":
    explain()
