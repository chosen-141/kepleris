"""Search the OGLE archive for changes in the flux distribution without folding."""

import sys

sys.path.insert(0, "../magellanic")
from common import *
from multiprocessing import Pool


def prep(n, band="I"):
    chunks = []
    for survey in ["3", "4"]:
        t, m, s = series(n, survey + band)
        if len(t):
            chunks.append(np.column_stack((t, m, s)))
    if not chunks:
        return [np.array([])] * 3
    return np.vstack(chunks).T


edges = [0, 5100, 6500, 8000, 9000, 12000]


def run(r):
    n = r["name"]
    t, m, s = prep(n)
    if len(t) < 180:
        return []
    f = 10 ** (-0.4 * (m - np.median(m)))
    rows = []
    for k, (a, b) in enumerate(zip(edges, edges[1:])):
        ix = (t >= a) & (t < b)
        if ix.sum() < 65:
            continue
        y = f[ix]
        u = t[ix]
        lo, l, p, mid, q, h, hi = np.quantile(
            y, [0.015, 0.04, 0.2, 0.5, 0.8, 0.96, 0.985]
        )
        noise = max(0.003, np.median(s[ix]) * 0.921 * mid, (hi - mid) / 2.2)
        rows.append(
            [
                n,
                k,
                len(y),
                np.ptp(u),
                len(set(np.floor(u))),
                mid,
                noise,
                mid - lo,
                mid - l,
                mid - y.min(),
                q - p,
                hi - mid,
            ]
        )
    return rows


def census():
    d = catalog().reset_index()
    a = d[d.name.str.contains("-ECL-")]
    get("lmc_4")
    get("smc_4")
    get("lmc_3")
    get("smc_3")
    print(len(a), flush=True)
    with Pool(3) as p:
        z = [
            r
            for rows in p.imap(run, a[["name"]].to_dict("records"), chunksize=100)
            for r in rows
        ]
    tab = pd.DataFrame(
        z,
        columns="name block n span nights mid sig low tail extreme spread upper".split(),
    )
    tab.to_csv(C / "windowstats.csv", index=False, float_format="%.7g")
    print(len(tab), tab.name.nunique(), tab.n.sum())


if __name__ == "__main__":
    census()
