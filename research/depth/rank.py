from model import *


def ranking():
    d = merged_data()
    g = pd.read_csv(C / "gauss.csv").set_index("name")
    i = g.groupby(level=0).cumcount()
    rows = []
    for k, j in [(0, 2), (0, 1), (1, 2)]:
        x = g[i == k]
        y = g[i == j]
        z = y - x
        test = pd.DataFrame(index=x.index)
        for v in ["1", "2"]:
            test["dd" + v] = z["d" + v]
            test["free" + v] = z["D" + v]
            test["z" + v] = z["d" + v] / np.hypot(x["e" + v], y["e" + v])
            test["rel" + v] = y["d" + v] / y.base - x["d" + v] / x.base
            test["shift" + v] = z["AC"[int(v) - 1]]
        test["delta"] = z.base
        test["ell"] = z.cos2
        test["ph1"] = x.a
        test["ph2"] = x.c
        test["width"] = x.w
        test["width2"] = x.v
        test["compare"] = str(k + 1) + str(j + 1)
        test["strength"] = np.sign(test.z1 * test.z2) * np.minimum(
            abs(test.z1), abs(test.z2)
        )
        rows.append(test)
    b = pd.concat(rows).sort_values("strength", ascending=False)
    return b[~b.index.duplicated()].join(
        d[["P", "I", "ra", "dec", "field", "note", "old", "jur", "n", "score", "rank"]]
    )


if __name__ == "__main__":
    z = ranking()
    z.to_csv(C / "ranking.csv")
    print(
        z[(z.note == "") & ~z.jur][
            [
                "compare",
                "dd1",
                "dd2",
                "free1",
                "free2",
                "shift1",
                "shift2",
                "delta",
                "ell",
                "width",
                "strength",
            ]
        ]
        .round(3)
        .head(28)
        .to_string()
    )
