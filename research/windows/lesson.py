"""Choose additional real OGLE light curves for a masked exercise."""

from census import *


def run():
    a = pd.read_csv(C / "framepool.csv").iloc[30:].copy()
    cols = ["before", "first", "middle", "last", "after"]
    a["noise"] = a.scatter.clip(lower=0.005)
    a["hits"] = (a[cols].div(a.noise, axis=0) > 4).sum(axis=1)
    z = pd.concat(
        [a[a.hits == n].sample(4, random_state=931 + n) for n in [0, 1, 2]]
    ).sample(frac=1, random_state=94)
    z.index = list("ABCDEFGHIJKL")
    d = z[["noise"] + cols] * 1000
    d.round(2).to_csv("unlabelled.csv", index_label="case")
    g = d[cols].div(d.noise, axis=0)
    key = z[["name", "hits"]].copy()
    key["largestRatio"] = g.max(axis=1)
    key["centralMinimum"] = g[cols[1:4]].min(axis=1)
    key.round(3).to_csv("key.csv", index_label="case")
    print(key.hits.value_counts())


if __name__ == "__main__":
    run()
