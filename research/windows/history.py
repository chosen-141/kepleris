"""Confront the TESS-only timing fit with the optical record and period subdivisions."""

from event import *


def run():
    ed = pd.read_csv("edges.csv").set_index("quantity")
    shape = pd.read_csv("shape.csv").iloc[0]
    p = ed.loc["spacing"].fit
    c = ed.loc["predictedOGLE"].fit + shape.flatHalf + shape.ingress / 2
    rows = []
    t, m, s = prep(target)
    early = t < 5100
    l = m - np.where(early, np.median(m[early]), np.median(m[~early]))
    for k in range(-8, 4):
        date = c + k * p
        i = np.argmin(abs(t - date))
        j = abs(t - date) < 0.75
        rows.append(
            [
                k,
                date,
                Time(date + 2450000, format="jd").iso[:10],
                j.sum(),
                t[i],
                t[i] - date,
                l[i],
                s[i],
                np.median(l[j]) if sum(j) else np.nan,
            ]
        )
    d = pd.DataFrame(
        rows,
        columns="cycle center calendar inCore nearest offset magLoss magErr medianCore".split(),
    )
    d.to_csv("history.csv", index=False, float_format="%.12g")
    print(d.iloc[:9].round(4).to_string(index=False))
    rows = []
    for band in ["3I", "4I", "3V", "4V"]:
        t, m, s = series(target, band)
        dev = m - np.median(m)
        for k in range(1, 11):
            q = p / k
            cyc = np.rint((t - c) / q)
            j = (cyc != 0) & (abs(t - c - cyc * q) < 0.75)
            a = j & (dev < 0.025) & (s < 0.015)
            rows.append(
                [
                    band,
                    k,
                    q,
                    sum(j),
                    len(set(cyc[j])),
                    sum(dev[j] > 0.045),
                    sum(a),
                    len(set(cyc[a])),
                ]
            )
    z = pd.DataFrame(
        rows, columns="band divisor period n covered deep normal contradicted".split()
    )
    z.to_csv("divisors.csv", index=False, float_format="%.10g")
    g = pd.read_csv(C / "windowstats.csv")
    d = pd.read_csv("singles.csv")
    out = []
    for name, y in [("census", g), ("multinight", d), ("short", d[d.period < 20])]:
        out.append(
            [name, y.name.nunique(), len(y), y.n.sum() if name == "census" else None]
        )
    pd.DataFrame(out, columns="sample objects rows observations".split()).to_csv(
        "totals.csv", index=False
    )


if __name__ == "__main__":
    run()
