"""Shape tests on the strongest late cases. Quote integer period aliases."""

from follow import *


def run():
    d = targets()
    z = pd.read_csv("seeds.csv")
    out = []
    for k, rank in [(9471268, 1), (10460984, 3), (7747425, 4)]:
        m = d[d.kepid == k]
        print(
            k,
            m[["kepler_name", "koi_period", "koi_duration", "koi_depth"]].to_string(
                index=False
            ),
        )
        a = z[(z.kic == k) & (z.sign == 1) & (z["rank"] == rank)].iloc[0]
        data = clean(k, m)
        for which, use in [("train", data[0] < 1090), ("late", data[0] >= 1090)]:
            v = data[:, use]
            for h in [1, 0.75, 0.5]:
                r = a.copy()
                r.duration *= h
                values, e = measure(v, r, np.array([0.0]))
                t, x, y = np.array(e).T
                epoch = np.rint((t - a.epoch) / a.period).astype(int)
                half = [np.mean(x[epoch % 2 == i]) for i in (0, 1)]
                out.append(
                    [
                        k,
                        which,
                        h,
                        *values[:5],
                        *half,
                        np.min((sum(x) - x) / (len(x) - 1)),
                        np.max((sum(x) - x) / (len(x) - 1)),
                    ]
                )
    a = pd.DataFrame(
        out,
        columns="kic split relative_width n mean median sap positive even odd min_omit max_omit".split(),
    )
    print(a.round(1).to_string(index=False))
    a.to_csv("shapes.csv", index=False, float_format="%.7g")


if __name__ == "__main__":
    run()
