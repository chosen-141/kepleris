"""Prior sensitivity of a one-event interpretation of BKJD 389.32 on Kepler-100."""

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from scipy.stats import qmc

from noise import kernel
from scan import DT, distance, load, load_catalog


def visibility(obs, T, H, P):
    # Count every alternate primary whose contacts overlap any unmasked exposure.
    hidden = np.ones(len(T), dtype=bool)
    for cycle in [1, -1] + list(range(2, 32)) + list(range(-2, -8, -1)):
        a = T + cycle * P
        j = np.where(hidden & (a > obs[0] - 1) & (a < obs[-1] + 1))[0]
        if not len(j):
            continue
        h = 0.5 * (H[j] + DT)
        hidden[j] = np.searchsorted(obs, a[j] + h) == np.searchsorted(obs, a[j] - h)
    return hidden


def loss(t, T, H, r, b):
    # Small-planet limb-darkening approximation. Integrate eleven sub-exposures.
    out = np.zeros((len(T), len(t)))
    maxd = (1 + r) ** 2 - b * b
    for j in range(-5, 6):
        offset = t[None, :] + DT * j / 11 - T[:, None]
        d2 = b[:, None] ** 2 + (2 * offset / H[:, None]) ** 2 * maxd[:, None]
        w = (1 - np.sqrt(d2)) / r[:, None]
        i, l = np.where(w > -1)
        z = w[i, l].clip(-1, 1)
        frac = (np.arccos(-z) + z * np.sqrt(1 - z * z)) / np.pi
        intensity = (0.42 + 0.58 * np.sqrt(np.maximum(0, 1 - d2[i, l]))) / (
            1 - 0.58 / 3
        )
        out[i, l] += r[i] ** 2 * 1e6 * intensity * frac / 11
    return out


def quant(x, w):
    s = np.argsort(x)
    return np.interp([0.16, 0.5, 0.84], np.cumsum(w[s]) / np.sum(w), x[s])


def main():
    k = 6521045
    K, tt = load_catalog()
    X = load(k)
    m = distance(X[0], K[k], tt) > 1
    t = X[0, m]
    S = pd.read_csv("cohort.csv").set_index("kepid").loc[k]
    R, M = S.rstar, S.mstar
    event = pd.read_csv("kernel.csv").query("kic==@k and 389<bk<390")
    e = 389.3235
    u = abs(t - e) < 2.4 * 30 * DT
    flux = X[1, m][u]
    data = (1 - flux / np.median(flux)) * 1.0e6
    tr = t[u]
    delta = abs(tr[:, None] - tr)
    weights = []
    for row in event.itertuples():
        K = kernel(delta, np.log([row.amp, row.ell, row.white]), row.kernel)
        W = solve_triangular(np.linalg.cholesky(K), np.eye(len(tr)), lower=True)
        q = np.linalg.qr(W @ np.column_stack([tr * 0 + 1, tr - e]))[0]
        weights.append((row.kernel, W - q @ (q.T @ W)))
    # One occurrence. Uniform log P maps to uniform log H under constant chord speed.
    # Sample a local duration and center range. Eccentric-case prior is uniform after
    # conditioning on transit. We do not infer a population occurrence rate.
    size = 23
    S = qmc.Sobol(d=6, scramble=True, seed=625448).random_base2(size)
    T = e + (S[:, 0] - 0.5) * 0.16
    H = np.exp(np.log(9) + S[:, 1] * np.log(21 / 9)) / 24
    r = np.exp(np.log(0.006) + S[:, 2] * np.log(0.05 / 0.006))
    b = S[:, 3] * 0.995
    P0 = (
        np.pi
        * H
        * 215.03
        * M ** (1 / 3)
        / (365.25 ** (2 / 3) * R * np.sqrt((1 + r) ** 2 - b * b))
    ) ** 3
    ecc = 0.45 * S[:, 4]
    P1 = P0 * ((1 + ecc * np.sin(2 * np.pi * S[:, 5])) / np.sqrt(1 - ecc**2)) ** 3
    beta = []
    for P in (P0, P1):
        valid = (P > 40) & (P < 10000)
        valid[valid] = visibility(t, T[valid], H[valid], P[valid])
        beta.append(valid)
    obs = np.where(beta[0] | beta[1])[0]
    print("selected", len(obs), flush=True)
    ll = np.zeros((2, len(S)))
    for l in range(0, len(obs), 1024):
        j = obs[l : l + 1024]
        d = loss(tr, T[j], H[j], r[j], b[j])
        for i, (kind, A) in enumerate(weights):
            model = d @ A.T
            ll[i, j] = model @ (A @ data) - 0.5 * (model * model).sum(axis=1)
        if l % 32768 == 0:
            print(l, flush=True)
    results = []
    mass = []
    fields = ["bk", "hours", "ratio", "radius", "b", "period", "a_au"]
    for i, (kind, A) in enumerate(weights):
        for case, P, mask in zip(["circular", "eccentric"], [P0, P1], beta):
            for power in [size - 1, size]:
                for label, maxp, penalty in [
                    ("log", 10000, 0),
                    ("short", 3000, 0),
                    ("phase", 10000, 1),
                ]:
                    j = np.where(mask & (P < maxp) & (np.arange(len(S)) < 2**power))[0]
                    values = ll[i, j] - penalty * np.log(P[j])
                    w = np.exp(values - values.max())
                    w /= w.sum()
                    row = [
                        kind,
                        case,
                        label,
                        2**power,
                        len(j),
                        1 / np.sum(w * w),
                        w.max(),
                        w[P[j] > 1202].sum(),
                    ]
                    for a in [
                        T,
                        H * 24,
                        r,
                        r * R * 109.1,
                        b,
                        P,
                        ((P / 365.25) ** 2 * M) ** (1 / 3),
                    ]:
                        row.extend(quant(a[j], w))
                    results.append(row)
                    if power == size:
                        for mn, mx in [
                            (40, 340),
                            (340, 350),
                            (350, 600),
                            (600, 850),
                            (850, 1202),
                            (1202, 2000),
                            (2000, 3000),
                            (3000, 10000),
                        ]:
                            mass.append(
                                [
                                    kind,
                                    case,
                                    label,
                                    mn,
                                    mx,
                                    w[(P[j] >= mn) & (P[j] < mx)].sum(),
                                ]
                            )
    cols = "kernel orbit prior N passed ESS max_weight beyond".split() + [
        f"{name}{q}" for name in fields for q in [16, 50, 84]
    ]
    pd.DataFrame(results, columns=cols).to_csv(
        "conditional.csv", index=False, float_format="%.10g"
    )
    pd.DataFrame(mass, columns="kernel orbit prior start stop mass".split()).to_csv(
        "sensitivity.csv", index=False, float_format="%.9g"
    )


if __name__ == "__main__":
    main()
