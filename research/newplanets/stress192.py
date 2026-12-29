"""Sensitivity to search windows, one missing quarter and a possible common eclipse period."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from acquire import HERE
from analyze import step
from audit192 import H, P, fit_events, report
from shape192 import TRIALS, covered, kernels, project, solve


def joint(raw):
    windows = []
    for name, p, e, h in TRIALS[::2]:
        A = covered(raw, p, e, h)
        t, n, y, s = A.dt.values, A.cycle.values, A.y.values, A.s.values
        yy = -project(t, y, n)
        windows.append((t, n, yy, s, p))

    def score(theta):
        dp, d1, d2, h1, h2 = theta
        trial = P + dp / 40
        total = 0
        for (t, n, y, s, p), shift, hh in zip(windows, [d1, d2], [h1, h2]):
            x = kernels(t, n, hh, 0.04, shift - 19 * (trial - p), trial - p, "trap")
            v = project(t, x, n) / s
            total += max(0, v @ (y / s)) ** 2 / max(v @ v, 1e-18)
        return -total

    results = []
    for start in [P, (P + TRIALS[-1][1]) / 2, TRIALS[-1][1]]:
        a = np.array([(start - P) * 40.0, 0.0, 0.0, H, H / 2])
        m = minimize(
            score,
            a,
            method="Nelder-Mead",
            bounds=[
                (-0.55, 0.20),
                (-0.10, 0.10),
                (-0.10, 0.10),
                (0.05, 0.36),
                (0.05, 0.36),
            ],
            options={
                "initial_simplex": np.vstack(
                    [a, a + np.diag([0.06, 0.02, 0.02, 0.035, 0.03])]
                ),
                "maxiter": 1300,
                "xatol": 1e-7,
            },
        )
        results.append(
            {
                "start": start,
                "period": P + m.x[0] / 40,
                "offsetA": m.x[1],
                "offsetC": m.x[2],
                "hoursA": m.x[3] * 24,
                "hoursC": m.x[4] * 24,
                "score": -m.fun,
            }
        )
    out = pd.DataFrame(results)
    print(out.to_string(index=False), flush=True)
    out.to_csv(HERE / "shared192.csv", index=False, float_format="%.11g")


def main(root):
    X = pd.read_pickle(root / "x192.pkl")
    raw = X[X.distance_ttv > 1.05]
    joint(raw)
    tests = []
    draws = []
    profiles = []
    for name, p, e, h in TRIALS:
        D, V = fit_events(raw, p, e, h)
        for case, mask, mult, side, order in [
            ("base", "distance_ttv", 1.05, (0.75, 1.75), 1),
            ("wide_mask", "distance_ttv", 1.6, (0.75, 1.75), 1),
            ("double_mask", "distance_ttv", 2, (0.75, 1.75), 1),
            ("near", "distance_ttv", 1.05, (0.65, 1.4), 1),
            ("wide", "distance_ttv", 1.05, (0.9, 2.6), 1),
            ("far", "distance_ttv", 1.05, (1.2, 4.0), 1),
            ("quad", "distance_ttv", 1.05, (0.75, 2.6), 2),
            ("cubic", "distance_ttv", 1.05, (0.75, 3.5), 3),
        ]:
            Y, _ = fit_events(X[X[mask] > mult], p, e, h, side=side, order=order)
            tests.append([name, case, *report(Y)])
        for phase in [0.25, 0.5, 0.75]:
            Y, _ = fit_events(raw, p, e + p * phase, h)
            tests.append([name, f"phase_{phase}", *report(Y)])
        for cut in ["train", "check"]:
            tests.append([name, cut, *report(D[D.check == (cut == "check")])])
        for mask, label in [
            (D.cycle % 2 == 0, "even"),
            (D.cycle % 2 == 1, "odd"),
            (D.n >= int(0.9 * h / step), "full_core"),
            ((D.left >= 4) & (D.right >= 4), "secure_base"),
        ]:
            tests.append([name, label, *report(D[mask])])
        for q, Y in D.groupby("channel"):
            tests.append([name, f"channel_{q}", *report(Y)])
        for j in range(-17, 18):
            z = V[abs(V[:, 1] - step * j) < step / 2]
            if len(z) < 3:
                continue
            profiles.append(
                [
                    name,
                    step * j * 24,
                    len(z),
                    z[:, 2].mean(),
                    z[:, 2].std(ddof=1) / np.sqrt(len(z)),
                    z[:, 3].mean(),
                ]
            )
        Y = covered(raw, p, e, h)
        for missing in sorted(Y.q.unique()):
            a, b, d, s, se, _G = solve(Y[Y.q != missing], h)
            draws.append([name, missing, p + b, e + a, d * 24, s, s / se])
    T = pd.DataFrame(
        tests,
        columns=[
            "trial",
            "test",
            "n",
            "depth",
            "se",
            "z",
            "sap",
            "median",
            "positive",
            "drop_max",
            "difference",
        ],
    )
    T.to_csv(HERE / "stress192.csv", index=False, float_format="%.9g")
    D = pd.DataFrame(
        draws, columns=["trial", "omit_q", "period", "epoch", "hours", "depth", "z"]
    )
    D.to_csv(HERE / "delete192.csv", index=False, float_format="%.10g")
    print("delete-one errors")
    for name, g in D.groupby("trial"):
        print(name, len(g), g.iloc[:, 2:].std(ddof=0) * np.sqrt(len(g) - 1))
    pd.DataFrame(
        profiles, columns=["trial", "hours", "n", "depth", "se", "sap"]
    ).to_csv(HERE / "morph192.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
