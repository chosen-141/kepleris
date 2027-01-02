from census import *


def select():
    d = pd.read_csv(C / "windowstats.csv")
    d = d[(d.nights >= 40) & (d.span >= 180)]
    a = d[d.low > 0.06].merge(d, on="name", suffixes=("On", "Off"))
    a = a[(a.blockOn != a.blockOff) & (a.sigOn < 0.04) & (a.sigOff < 0.03)]
    # common fractional threshold for both blocks
    a["cut"] = np.maximum(0.05, 4 * np.maximum(a.sigOn, a.sigOff))
    a["ratio"] = a.lowOn / np.maximum(a.lowOff, 0.01)
    a["changed"] = abs(a.midOn - a.midOff)
    a = a[
        (a.lowOn > a.cut * 1.35)
        & (a.lowOff < 0.8 * a.cut)
        & (a.ratio > 3)
        & (a.changed < 0.045)
        & (a.upperOn < 0.06)
    ]
    m = catalog()
    rows = []
    for n, g in a.groupby("name"):
        t, y, s = prep(n)
        f = 10 ** (-0.4 * (y - np.median(y)))
        for r in g.itertuples():

            def getdepth(k, mid):
                j = (t >= edges[k]) & (t < edges[k + 1])
                return int((f[j] < mid - r.cut).sum())

            u = getdepth(r.blockOn, r.midOn)
            v = getdepth(r.blockOff, r.midOff)
            if v > 1 or u < 8:
                continue
            from scipy.stats import fisher_exact

            p = fisher_exact(
                [[u, r.nOn - u], [v, r.nOff - v]], alternative="greater"
            ).pvalue
            rows.append(
                [
                    n,
                    r.blockOn,
                    r.blockOff,
                    r.nOn,
                    r.nOff,
                    r.lowOn,
                    r.lowOff,
                    r.changed,
                    r.cut,
                    u,
                    v,
                    p,
                ]
            )
    a = pd.DataFrame(
        rows,
        columns="name on off nOn nOff lowOn lowOff shift cut deepOn deepOff fisher".split(),
    )
    a = a.sort_values("fisher").drop_duplicates("name").set_index("name").join(m)
    a["prev"] = a.index.isin(pd.read_csv("../depth/targets.csv").name)
    a["jur"] = a.old.isin(Path("../depth/jur.txt").read_text().split())
    a.to_csv("leads.csv", float_format="%.10g")
    return a


if __name__ == "__main__":
    a = select()
    print(len(a))
    print(
        a[(a.note == "") & ~a.jur][
            [
                "P",
                "on",
                "off",
                "nOn",
                "nOff",
                "deepOn",
                "deepOff",
                "lowOn",
                "lowOff",
                "prev",
            ]
        ]
        .round(3)
        .head(30)
        .to_string()
    )
