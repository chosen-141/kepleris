"""Successive-conjunction alias test on Kepler-82 c using previously published transit times."""

import numpy as np
import pandas as pd

from acquire import HERE
from kepler82 import basis, modes

D = pd.read_csv(HERE / "transit82.csv")
T = pd.read_csv(HERE / "timing.csv").query("kic==7366258").iloc[0]
P = float(T.period2)
REFERENCE = 75.732
t = D.bkjd.to_numpy()
y = D.observed_min.to_numpy()
e = D.err_min.to_numpy()
x = t - t.mean()
n = len(t)


def design(x, f, kind, components):
    B = basis(x, T.beat_d, kind)
    return np.column_stack([B] + [modes(x, m * f) for m in components])


def calculate(Y, train, H):
    wh = H[train] / e[train, None]
    b = np.linalg.lstsq(wh, Y[train] / e[train], rcond=None)[0]
    residual = Y - H @ b
    return b, residual, np.sum((residual[train] / e[train]) ** 2)


def cv(components, kind, f=1 / REFERENCE):
    H = design(x, f, kind, components)
    _b, r, s = calculate(y, np.ones(n, bool), H)
    results = [s, np.sqrt(np.mean(r**2))]
    for test in [t >= 1100]:
        _, R, _ = calculate(y, ~test, H)
        results.append(np.sqrt(np.mean(R[test] ** 2)))
    errs = np.empty(n)
    for group in np.array_split(np.arange(n), 7):
        train = np.ones(n, bool)
        train[group] = False
        _B, R, _S = calculate(y, train, H)
        errs[group] = R[group]
    results.append(np.sqrt(np.mean(errs**2)))
    a = np.linalg.pinv((H.T / e**2) @ H)
    h = np.sum((H @ a) * H / e[:, None] ** 2, axis=1)
    results.append(np.sqrt(np.mean((r / (1.0 - h)) ** 2)))
    return results


def run():
    trials = []
    for kind in ["fixed", "quartic"]:
        for harmonics in [[], [1], [2], [1, 2], [3], [1, 2, 3]]:
            trials.append(
                [kind, "+".join(map(str, harmonics)) or "base", *cv(harmonics, kind)]
            )
    Z = pd.DataFrame(
        trials,
        columns=[
            "baseline",
            "harmonics",
            "chi2",
            "rms_min",
            "last_min",
            "group_min",
            "loo_min",
        ],
    )
    print(Z.round(3).to_string(index=False))
    Z.to_csv(HERE / "predict82.csv", index=False, float_format="%.9g")
    grid = np.linspace(65, 95, 3001)
    output = []
    for kind in ["fixed", "quartic"]:
        for combo in [[1], [2], [1, 2], [1, 2, 3]]:
            B = np.stack([design(x, 1 / p, kind, combo) for p in grid])
            sol = np.linalg.pinv(B / e[None, :, None])
            b = sol @ (y / e)
            r = y[None, :] - np.einsum("ijk,ik->ij", B, b)
            rss = np.sum((r / e[None, :]) ** 2, axis=1)
            leverage = np.einsum("ijk,ikj->ij", B / e[None, :, None], sol)
            losses = rss[:, None] - ((r / e[None, :]) ** 2) / (1 - leverage)
            best = grid[losses.argmin(axis=0)]
            output.append(
                [
                    kind,
                    "+".join(map(str, combo)),
                    grid[rss.argmin()],
                    rss.min(),
                    np.std(best) * np.sqrt(n - 1),
                    best.min(),
                    best.max(),
                ]
            )
    Q = pd.DataFrame(
        output,
        columns=[
            "baseline",
            "harmonics",
            "period_d",
            "chi2",
            "jackknife_d",
            "lo_delete",
            "hi_delete",
        ],
    )
    print(Q.round(3).to_string(index=False))
    Q.to_csv(HERE / "aliases82.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    run()
