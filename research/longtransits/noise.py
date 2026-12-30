"""Stress-test boxlike signals against rough and differentiable GP variations."""

import numpy as np
import pandas as pd
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import minimize

from revisit import shape
from scan import DT, distance, load, load_catalog, medstd


def kernel(delta, par, kind):
    amp, ell, white = np.exp(par)
    w = delta / ell
    if kind == "OU":
        K = np.exp(-w)
    else:
        K = (1 + np.sqrt(3) * w) * np.exp(-np.sqrt(3) * w)
    K *= amp * amp
    K.flat[:: len(K) + 1] += white * white
    return K


def params(t, f, sig, kind):
    d = np.abs(t[:, None] - t[None, :])
    X = np.column_stack([t * 0 + 1, t])

    def cost(par):
        L = cholesky(kernel(d, par, kind), lower=True, check_finite=False)
        C = solve_triangular(L, np.column_stack([X, f]), lower=True, check_finite=False)
        B = C[:, :2]
        y = C[:, 2]
        res = y - B @ np.linalg.lstsq(B, y, rcond=None)[0]
        return np.log(np.diag(L)).sum() + 0.5 * res @ res

    sy = max(sig * 0.25, medstd(f))
    val = minimize(
        cost,
        np.log([sy, 0.5, sig]),
        method="L-BFGS-B",
        bounds=np.log(
            [[sig * 0.02, 20 * sy], [DT * 0.8, 6.0], [sig * 0.5, sig * 1.75]]
        ),
    )
    assert np.isfinite(val.fun)
    return val.x, val.success


def fit(le, X, m):
    # Training omits a guard band around the proposed signal.
    rows = []
    H = le.width * DT
    mask = m & (X[3] == le.q) & (np.abs(X[0] - le.bk) < 5)
    t = X[0, mask] - le.bk
    F = X[1:3, mask]
    F = (1 - F / np.median(F, axis=1)[:, None]) * 1.0e6 * le.sign
    trn = np.where(np.abs(t) > 0.79 * H)[0][::2]
    if len(trn) < 35:
        return rows
    use = abs(t) < 2.4 * H
    v = t[use]
    Z = F[:, use].T
    X0 = np.column_stack([v * 0 + 1, v])
    # Test a small range of centers and durations on a common covariance.
    vc, dc, ic = np.meshgrid(
        np.linspace(-0.25, 0.25, 15) * H,
        np.linspace(0.65, 1.35, 11) * H,
        [0.035, 0.1, 0.25],
    )
    vc = vc.reshape(-1, 1)
    dc = dc.reshape(-1, 1)
    ic = ic.reshape(-1, 1)
    tr = shape((v[None, :] - vc) / dc, dc, ic)
    du = v[None, :] - v[abs(v) < 1.45 * H][:, None]
    b = (du >= 0).astype(float)
    st = np.concatenate(
        [b]
        + [
            b * np.exp(-np.maximum(du, 0) / (tau * H))
            for tau in [0.035, 0.12, 0.35, 1.2]
        ]
    )
    for kind in ["OU", "M32"]:
        sig = medstd(
            np.diff(F[0])[(np.diff(t) < 1.4 * DT) & (abs(t[:-1]) > 0.8 * H)]
        ) / np.sqrt(2)
        pars, ok = params(t[trn], F[0, trn], sig, kind)
        W = cholesky(
            kernel(abs(v[:, None] - v), pars, kind), lower=True, check_finite=False
        )
        A = solve_triangular(
            W, np.column_stack([X0, Z, tr.T, st.T]), lower=True, check_finite=False
        )
        Q = np.linalg.qr(A[:, :2])[0]
        C = A[:, 2:] - Q @ (Q.T @ A[:, 2:])
        P = C[:, 2:]
        cross = P.T @ C[:, :2]
        n = np.sqrt((P**2).sum(axis=0))
        S = cross / np.maximum(n[:, None], 1.0e-10)
        j = S[: len(tr), 0].argmax()
        a = S[j, 0]
        z = abs(S[len(tr) :, 0]).max()
        # Apply PDC weights to aperture flux as a direction and scale check.
        rows.append(
            [
                le.kic,
                le.sign,
                le.bk,
                kind,
                len(trn),
                len(v),
                *np.exp(pars),
                int(ok),
                a,
                z,
                a * a - z * z,
                le.bk + vc[j, 0],
                dc[j, 0] * 24,
                ic[j, 0],
                S[j, 0] / n[j],
                1 / n[j],
                S[j, 1] / n[j],
            ]
        )
    return rows


def run():
    g, tt = load_catalog()
    F = pd.read_csv("singles.csv")
    rows = []
    for k, grp in F[F.box].groupby("kic"):
        X = load(k)
        m = distance(X[0], g[k], tt) > 1
        for le in grp.itertuples():
            val = fit(le, X, m)
            rows += val
            for u in val:
                print(
                    k,
                    le.sign,
                    u[3],
                    round(u[10], 2),
                    round(u[11], 2),
                    round(u[12], 2),
                    flush=True,
                )
    pd.DataFrame(
        rows,
        columns="kic sign bk kernel train n amp ell white converged box_z jump_z delta_chi2 t0 hours ingress_fraction loss se sap".split(),
    ).to_csv("kernel.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
