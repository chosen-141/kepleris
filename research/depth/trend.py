"""Intermediate sector trends, before pooling with endpoints."""

from validate import *
from scipy.stats import spearmanr


def run():
    a = pd.read_csv("space.csv")
    a = a[a.error >= 0.1]
    b = pd.concat([pd.read_csv(f + ".csv") for f in ["middle", "extra"]])
    b = b[b.error >= 0.1]
    assert len(a.merge(b, on=["name", "sector"])) == 0
    d = pd.read_csv("targets.csv").set_index("name")
    rows = []
    for n, x in b.groupby("name"):
        for label, y in [("extra", x), ("all", pd.concat([x, a[a.name == n]]))]:
            y = y.sort_values("t")
            t = y.t.to_numpy()
            z = np.sign(d.loc[n].dd1)
            if len(y) < 3:
                continue
            v = []
            for col in ["response", "aperture"]:
                f = y[col].to_numpy()
                slope = np.polyfit(t, f, 1)[0] * 365.25
                rho = spearmanr(t, f).statistic
                slopes = [
                    np.polyfit(np.delete(t, i), np.delete(f, i), 1)[0] * 365.25
                    for i in range(len(y))
                ]
                v.extend([slope, rho, min(slopes), max(slopes)])
            rows.append([n, label, len(y), z, *v])
    tab = pd.DataFrame(
        rows,
        columns="name sample n expected slope rho minSlope maxSlope aperture apRho minAp maxAp".split(),
    )
    tab.to_csv("trend.csv", index=False, float_format="%.6g")
    print(tab.round(3).to_string(index=False))


if __name__ == "__main__":
    run()
