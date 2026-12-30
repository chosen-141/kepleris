import numpy as np
import pandas as pd

from profile_fit import a, b, c, evaluate, events, exp, gather, model, profile, series


def summaries():
    fits = []
    rows = []
    folds = []
    for method in ["main", "sap"]:
        if method == "sap":
            gather(method)
        for p in [a, b, c]:
            for tag in exp:
                E = list(events(series(p, tag, method), p, tag))
                values = []
                for ev in E:
                    n, tc, q, x, w, _Q, y = ev
                    g, h = model(ev, p, tag)
                    rows.append([method, p.code, tag, n, tc, q, g / h, h**-0.5])
                    values.append([q, g, h])
                    for z, s in zip(x, y / w):
                        folds.append((method, p.code, tag, n, z * 24, s))
                v = np.asarray(values)
                depth, se, _chi = evaluate(E, p, tag)
                r = v[:, 1] - v[:, 2] * depth
                G = np.unique(v[:, 0])
                z = np.array([np.sum(r[v[:, 0] == j]) for j in G])
                error = (
                    np.linalg.norm(z) / v[:, 2].sum() * np.sqrt(len(z) / (len(z) - 1))
                )
                event_se = (
                    np.linalg.norm(r) / v[:, 2].sum() * np.sqrt(len(r) / (len(r) - 1))
                )
                omit = [evaluate([ev for ev in E if ev[2] != j], p, tag)[0] for j in G]
                amp, _e2, dt, sd, _gain = profile(E, p, tag)
                fits.append(
                    [
                        method,
                        p.code,
                        tag,
                        len(E),
                        len(G),
                        depth,
                        se,
                        event_se,
                        error,
                        min(omit),
                        max(omit),
                        dt,
                        sd,
                        amp,
                    ]
                )
    pd.DataFrame(
        fits,
        columns=[
            "method",
            "koi",
            "cadence",
            "n",
            "groups",
            "depth",
            "white_se",
            "event_se",
            "group_se",
            "min_omit",
            "max_omit",
            "t_opt_min",
            "white_t_se",
            "free_depth",
        ],
    ).to_csv("holdout.csv", index=False, float_format="%.8g")
    pd.DataFrame(
        rows,
        columns=["method", "koi", "cadence", "n", "tc", "group", "depth", "white_se"],
    ).to_csv("events.csv", index=False, float_format="%.10g")
    f = pd.DataFrame(folds, columns=["method", "koi", "cadence", "n", "hour", "flux"])
    f = f[f.method == "main"].copy()
    f["hr"] = np.floor(f.hour * 3) / 3 + 1 / 6
    f = f.groupby(["koi", "cadence", "hr", "n"]).flux.mean().reset_index()
    f.groupby(["koi", "cadence", "hr"]).flux.agg(["mean", "sem", "count"]).to_csv(
        "folded.csv", float_format="%.7g"
    )


def shams():
    rows = []
    for method in ["main", "sap"]:
        for p in [a, b]:
            data = series(p, "TESS", method)
            for off in np.linspace(0.7, p.p - 0.7, 301):
                E = list(events(data, p, "TESS", off))
                if len(E) < 10:
                    continue
                depth, se, _chi = evaluate(E, p, "TESS")
                rows.append([method, p.code, off, len(E), depth, se])
    sh = pd.DataFrame(
        rows, columns=["method", "koi", "offset_days", "n", "depth", "white_se"]
    )
    sh.to_csv("shams.csv", index=False, float_format="%.8g")
    print(sh.groupby(["method", "koi"]).depth.describe())


if __name__ == "__main__":
    summaries()
    shams()
