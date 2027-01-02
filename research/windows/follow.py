"""Test historical windows in every independent band and date group."""

from assess import *
from scipy.stats import mannwhitneyu


def chosen():
    d = read()
    return d[d.clean & ~d.known]


def test(r, t, m, j):
    p = phi(t, r)
    h = r.c1, r.c2, r.w1, r.w2
    eclipse = inside(p, h)
    # Count each night only once in each group
    day = np.floor(t[j])
    y = (
        pd.DataFrame(dict(night=day, mag=m[j], sel=eclipse[j]))
        .groupby(["night", "sel"])
        .mag.median()
        .reset_index()
    )
    a = y[y.sel].mag.to_numpy()
    b = y[~y.sel].mag.to_numpy()
    if not len(a) or not len(b):
        return [j.sum(), len(a), len(b), np.nan, np.nan, np.nan]
    return [
        j.sum(),
        len(a),
        len(b),
        np.median(a) - np.median(b),
        np.sum(a - np.median(b) > 0.05),
        mannwhitneyu(a, b, alternative="greater").pvalue,
    ]


def run():
    rows = []
    v = []
    for r in chosen().itertuples():
        for band in ["I", "V"]:
            t, m, e = prep(r.name, band)
            for k in range(5):
                j = sub(t, k)
                if j.any():
                    rows.append([r.name, k, band, *test(r, t, m, j)])
            for k in sorted(set(np.floor((t - 5100) / 365.25))):
                j = np.floor((t - 5100) / 365.25) == k
                v.append([r.name, k, band, *test(r, t, m, j)])
    for a, label in [(rows, "checks"), (v, "annual")]:
        pd.DataFrame(
            a, columns="name epoch band n inside outside dropMag over50 rankP".split()
        ).to_csv(label + ".csv", index=False, float_format="%.7g")
    d = pd.read_csv("checks.csv")
    print(
        d[d.band == "I"].pivot(index="name", columns="epoch", values="dropMag").round(4)
    )
    print(d[(d.band == "V") & (d.inside > 0) & (d.rankP < 0.02)].round(4))


if __name__ == "__main__":
    run()
