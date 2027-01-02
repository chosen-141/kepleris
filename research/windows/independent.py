"""Compare slopes on disjoint TESS sectors to those in the previous release."""

from census import *
from scipy.stats import spearmanr, binomtest


def run():
    d = pd.read_csv("additional.csv")
    old = pd.concat(
        [
            pd.read_csv("../depth/" + x + ".csv")
            for x in ["mast", "middle_log", "extra_log"]
        ]
    )
    assert d.merge(old, on=["name", "sector"]).empty
    sel = d[d.status == "ok"]
    print("total", len(d), len(sel), sel.n.sum())
    orig = pd.read_csv("../depth/trend.csv").query('sample=="extra"').set_index("name")
    rows = []
    for n, g in sel.groupby("name"):
        t = g.t.to_numpy()
        t = (t - np.mean(t)) / 365.25
        mode = np.where(g.dt > 0.013, 0, np.where(g.dt > 0.005, 1, 2))
        sign = np.sign(orig.loc[n].slope)
        for key, labels in [
            ("plain", np.ones(len(t))),
            ("mode", mode),
            ("cameraCCD", g.camera * 10 + g.ccd),
        ]:
            x = np.column_stack([pd.get_dummies(labels).values.astype(float), t])
            if np.linalg.matrix_rank(x) < x.shape[1]:
                continue
            A = np.linalg.pinv(x)
            z = []
            for col in ["response", "aperture"]:
                y = g[col].to_numpy()
                b = A @ y
                se = np.linalg.norm(
                    A[-1] * (y - x @ b) / np.maximum(0.005, 1 - (x * A.T).sum(1))
                )
                slopes = []
                for i in range(len(y)):
                    j = np.arange(len(y)) != i
                    slopes.append(np.linalg.lstsq(x[j], y[j], rcond=None)[0][-1])
                z.extend(
                    [b[-1], se, min(slopes), max(slopes), spearmanr(y, t).statistic]
                )
            rows.append([n, key, len(g), sign, *z])
    v = pd.DataFrame(
        rows,
        columns="name test n expected slope se min max rho aperture apSe apMin apMax apRho".split(),
    )
    v["both"] = (v.slope * v.expected > 0) & (v.aperture * v.expected > 0)
    v["robust"] = v.both & (v["min"] * v["max"] > 0) & (v.apMin * v.apMax > 0)
    v.to_csv("independent.csv", index=False, float_format="%.7g")
    print(v.groupby("test")[["both", "robust"]].sum())
    print(
        v[v.test == "plain"][
            [
                "name",
                "n",
                "expected",
                "slope",
                "se",
                "rho",
                "aperture",
                "apSe",
                "robust",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
