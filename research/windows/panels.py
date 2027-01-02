"""Derived phase and time summaries used by the figures and explorer."""

from event import *


def run():
    rows = []
    r = catalog().loc[target]
    for b in ("I", "V"):
        t, z, e, _, _ = event_data(b)
        for day in range(10377, 10386):
            i = np.flatnonzero(np.floor(t) == day)
            if not len(i):
                continue
            for j in np.array_split(i, min(5, len(i))):
                rows.append(
                    [
                        b,
                        t[j].mean(),
                        len(j),
                        np.median(z[j]),
                        np.median(e[j]) / len(j) ** 0.5,
                    ]
                )
    pd.DataFrame(rows, columns="band time n loss err".split()).to_csv(
        "event_bins.csv", index=False, float_format="%.10g"
    )
    t, m, s = series(target)
    z = []
    for k in ["08817", "09093"]:
        T, M, S = series("OGLE-LMC-ECL-" + k)
        for c in [9946.55, 10381.59]:
            j = abs(T - c) < 0.9
            z.append([k, c, j.sum(), np.median(M[j]) - np.median(M)])
    pd.DataFrame(z, columns="star epoch n drop".split()).to_csv(
        "coincidence.csv", index=False, float_format="%.8g"
    )
    a = pd.read_csv("allowed.csv")
    q = a.groupby(["band", "centerError", "halfCore"]).agg(
        first=("lower", "min"), ranges=("lower", "size")
    )
    q.to_csv("periods.csv")
    a[a.lower < 540].groupby(["band", "centerError"]).head(8).to_csv(
        "first_ranges.csv", index=False
    )
    from assess import read

    d = read()
    d[d.clean].to_csv("selection.csv", index=False, float_format="%.8g")
    d = pd.read_csv("singles.csv")
    d[d.period < 20].head(50).to_csv("isolation.csv", index=False)
    m = pd.read_csv("sector64.csv")
    sig = pd.read_csv("residual64.csv")
    print("offset", np.max(abs(m.time - sig.time)))
    print("OGLE observations", len(t))


if __name__ == "__main__":
    run()
