from event import *


def run():
    out = []
    for h in [8029.8753, 10046.5]:
        d = catalog()
        z = d[d.field.fillna("").str.startswith("LMC510.10.")]
        agg = []
        for n in z.index:
            t, m, s = series(n)
            j = abs(t - h) < 0.09
            u = (abs(t - h) < 150) & (abs(t - h) > 2)
            if j.any() and u.sum() > 4:
                agg.append(
                    [
                        n,
                        np.median(m[j]) - np.median(m[u]),
                        np.median(s[j]),
                        1.4826 * np.median(abs(m[u] - np.median(m[u]))),
                    ]
                )
        a = pd.DataFrame(agg, columns=["n", "drop", "err", "sig"])
        a["score"] = a["drop"] / np.maximum(a.err, a.sig)
        print(len(a), a["drop"].median(), a.nlargest(3, "score"))
        out.append(
            [
                h,
                len(a),
                a["drop"].median(),
                a[a.n == target]["drop"].item(),
                sum(a.score >= a[a.n == target].score.item()),
            ]
        )
    pd.DataFrame(
        out, columns="center controlsPlusTarget typical targetDrop rank".split()
    ).to_csv("earlier.csv", index=False)


if __name__ == "__main__":
    run()
