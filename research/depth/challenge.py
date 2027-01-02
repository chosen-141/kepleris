"""Predict held-out years against flexible clock-only nuisance model."""

from validate import *


def challenge(r, band):
    t, p, f, s = phot(info(r), band)
    x, g = basis(p, t, [r.ph1, r.ph2, r.width, r.width2])
    u = (t - 7800) / 4500
    alt = g @ np.array([r.dd1, r.dd2])
    # quadratic timing and changes to the two out-of-eclipse harmonics
    z = np.column_stack((x, u[:, None] * x[:, 1:5], u**2, u[:, None] ** 2 * x[:, 7:9]))
    groups = np.floor((t - 5100) / 365.25)
    result = []
    for yr in np.unique(groups):
        j = groups != yr
        vals = []
        for M in [z, np.column_stack((z, alt))]:
            w = np.ones(j.sum())
            for _ in range(4):
                b = np.linalg.lstsq(w[:, None] * M[j], f[j] * w, rcond=1e-6)[0]
                res = f[j] - M[j] @ b
                sig = max(0.004, np.median(s[j]), np.median(abs(res)) * 1.48)
                w = np.minimum(1, 3 * sig / np.maximum(abs(res), 1e-8))
            # clip both losses at 0.08 flux to stop single bad points dominating
            vals.append(
                np.minimum(0.08, abs(f[~j] - M[~j] @ b))
                @ np.minimum(0.08, abs(f[~j] - M[~j] @ b))
            )
        result.append([r.name, band, yr, (~j).sum(), *vals, b[-1]])
    return result


def history(r):
    if not len(series(r.name, "3I")[0]):
        return []
    t, p, f, s = phot(info(r), "3I")
    h = [r.ph1, r.ph2, r.width, r.width2]
    # use same periodic shape as OGLE IV but refit eclipse centres within .04
    q = shape(p, f, s, h)
    b, e, noise = fit(p, f, s, q)
    return [r.name, len(t), *q, *b[-2:], *e[-2:], noise]


if __name__ == "__main__":
    d = pd.read_csv("targets.csv")
    rows = [
        j
        for r in d.itertuples(index=False)
        for k in ["4I", "4V"]
        for j in challenge(r, k)
    ]
    a = pd.DataFrame(rows, columns="name band block n clock depth scale".split())
    a.to_csv(C / "cv.csv", index=False)
    a["wins"] = a.depth < a.clock
    v = (
        a.groupby(["name", "band"])
        .agg(
            {
                "n": "sum",
                "block": "count",
                "clock": "sum",
                "depth": "sum",
                "wins": "sum",
                "scale": "min",
            }
        )
        .reset_index()
    )
    v["gain"] = 1 - v.depth / v.clock
    v.to_csv("prediction.csv", index=False, float_format="%.6g")
    b = pd.DataFrame(
        [x for r in d.itertuples(index=False) if (x := history(r))],
        columns="name n phase1 phase2 width1 width2 primary secondary e1 e2 noise".split(),
    )
    b.to_csv("history.csv", index=False, float_format="%.6g")
    print(
        v[v.name.isin(d[~d.known].name)]
        .pivot(index="name", columns="band", values="gain")
        .round(3)
    )
