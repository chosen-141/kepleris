from validate import *


def annual(r):
    rows = []
    for band in ["3I", "4I", "4V"]:
        if not len(series(r.name, band)[0]):
            continue
        t, p, f, s = phot(info(r), band)
        h = [r.ph1, r.ph2, r.width, r.width2]
        yr = np.floor((t - 5100) / 365.25)
        for season in sorted(set(yr) | {100}):
            j = yr == season if season != 100 else yr != season
            if j.sum() < 24:
                continue
            x = design(p[j], h)
            if np.linalg.cond(x) > 100:
                continue
            b, e, sig = fit(p[j], f[j], s[j], h)
            a = x[:, 5:7].sum(1)
            y = f[j] - x[:, :5] @ b[:5]
            c = (x[:, 5:7] ** 2).sum(0)
            rows.append(
                [
                    r.name,
                    band,
                    season,
                    j.sum(),
                    np.median(t[j]),
                    b[0],
                    *b[-2:],
                    *e[-2:],
                    sig,
                    *c,
                ]
            )
    return rows


if __name__ == "__main__":
    d = pd.read_csv("targets.csv")
    y = pd.DataFrame(
        [l for r in d.itertuples(index=False) for l in annual(r)],
        columns="name band year n t base primary secondary e1 e2 noise info1 info2".split(),
    )
    y.to_csv("years.csv", index=False, float_format="%.6g")
    g = y[(y.year < 100) & (y.band == "4I")]
    for n in d[~d.known].name:
        x = g[g.name == n]
        print(n[5] + n[-5:], " ".join(str(round(v * 100)) for v in x.primary))
