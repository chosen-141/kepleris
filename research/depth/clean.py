"""Apply the low-noise veto to TESS sector summaries and the endpoint test."""

from validate import *


def run():
    z = pd.read_csv("space.csv")
    d = pd.read_csv("targets.csv").set_index("name")
    x = pd.concat([z, pd.read_csv("middle.csv"), pd.read_csv("extra.csv")])
    print("retained", len(x[x.error >= 0.1]), x[x.error >= 0.1].n.sum())
    rows = []
    for n, s in z.groupby("name"):
        r = d.loc[n]
        expected = np.sign(r.dd1)
        s = s.sort_values("sector")
        a = s[s.sector <= 20]
        b = s[s.sector >= 80]
        a = a[a.error >= 0.1]
        b = b[b.error >= 0.1]
        if min(len(a), len(b)) < 2:
            continue
        g = pd.concat([a, b])
        out = []
        for field, err in [("response", "error"), ("aperture", "apError")]:
            w = []
            for k in (a, b):
                y = k[field]
                w.extend(
                    [
                        y.mean(),
                        max(y.std() / len(k) ** 0.5, np.linalg.norm(k[err]) / len(k)),
                    ]
                )
            out.extend([*w, (w[2] - w[0]) * expected / np.hypot(w[1], w[3])])
        radius = g.peakRadius.median()
        rows.append([n, expected, len(a), len(b), *out, radius])
    u = pd.DataFrame(
        rows,
        columns="name expected nEarly nLate early seEarly late seLate signedZ apEarly aeEarly apLate aeLate apZ radius".split(),
    )
    u["support"] = (u.radius < 1.5) & (u.signedZ > 3) & (u.apZ > 3)
    print(
        u[u.support | ((u.signedZ < -2) & (u.apZ < -2))].round(2).to_string(index=False)
    )
    u.to_csv("endpoints.csv", index=False, float_format="%.7g")


if __name__ == "__main__":
    run()
