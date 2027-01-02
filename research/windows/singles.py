"""Scout additional multi-night dimmings directly in high cadence OGLE-IV data."""

from fields import *


def search(r):
    t, m, e = series(r.name)
    return detect(r, t, m, e)


def detect(r, t, m, e):
    sel = t >= 9700
    if sel.sum() < 850:
        return []
    t, m, e = t[sel], m[sel], e[sel]
    # require absolute dimming above local noise and enough samples before, during and after
    g = np.floor(t).astype(int)
    index = g - g.min()
    baseline = np.median(m)
    dev = m - baseline
    sig = max(0.004, np.median(e), 1.48 * np.median(abs(dev)))
    th = max(0.03, 4 * sig)
    k = dev > th
    if sum(k) < 10 or sum(k) > 0.06 * len(t):
        return []
    nights = np.unique(g[k])
    spans = np.split(nights, np.flatnonzero(np.diff(nights) > 2) + 1)
    out = []
    for days in spans:
        if len(days) < 2 or np.ptp(days) > 10:
            continue
        i = (g >= days.min()) & (g <= days.max())
        if (k & i).sum() < 10:
            continue
        strong = np.bincount(index[k & i])
        if sum(strong >= 3) < 2:
            continue
        j = (g >= days.min() - 10) & (g <= days.max() + 10) & ~i
        if j.sum() < 15:
            continue
        # score by total excess squared, downweight non-isolated signals
        depth = np.percentile(dev[i], 85) - np.median(dev[j])
        if depth < th:
            continue
        score = depth / sig * np.sqrt((k & i).sum()) / np.sqrt(1 + (k & ~i).sum())
        out.append(
            [
                r.name,
                r.P,
                days.min(),
                days.max(),
                len(t),
                sig,
                depth,
                (k & i).sum(),
                (k & ~i).sum(),
                score,
            ]
        )
    return out


if __name__ == "__main__":
    d = pd.concat([pd.read_csv(C / (k + "_4.csv")) for k in ("lmc", "smc")])
    x = catalog().loc[d[(d.band == "I") & (d.n >= 1050)].name].reset_index()
    from types import SimpleNamespace

    with Pool(3) as pool:
        rows = [
            j
            for z in pool.imap(
                search,
                [SimpleNamespace(**r) for r in x.to_dict("records")],
                chunksize=20,
            )
            for j in z
        ]
    tab = pd.DataFrame(
        rows, columns="name period start end n sigma depth during other score".split()
    ).sort_values("score", ascending=False)
    print(len(x), len(tab))
    print(tab.head(12).round(4).to_string(index=False))
    tab.to_csv("singles.csv", index=False, float_format="%.8g")
