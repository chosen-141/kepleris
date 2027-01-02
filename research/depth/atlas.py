"""Build a standalone catalogue viewer using only derived measurements."""

from pathlib import Path
import pandas as pd, json


def build():
    def read(k):
        return pd.read_csv(k + ".csv")

    v = read("validation")
    d = read("targets")
    a = read("years")
    b = pd.concat([read("space"), read("middle"), read("extra")])
    p = read("prediction")
    b = b[b.error >= 0.1]
    s = read("endpoints")
    z = []
    for r in d.itertuples(index=False):
        n = r.name
        m = v[(v.name == n) & (v.band == "4V")].iloc[0]
        q = p[(p.name == n) & (p.band == "4V")].iloc[0]

        def data(x, cols):
            return (
                x[x.name == n].sort_values("t")[cols.split()].round(5).values.tolist()
            )

        u = s[s.name == n]
        note = (
            "Known comparison"
            if r.known
            else "V test passed"
            if m.strict
            else "V inconclusive"
        )
        if len(u):
            k = u.iloc[0]
            note += " · " + (
                "TESS trend agrees"
                if k.support
                else "TESS opposite direction"
                if k.apZ < -2 and k.signedZ < -2
                else "TESS inconclusive"
            )
        z.append(
            dict(
                name=n,
                period=r.P,
                n=r.n,
                z=round(m.z, 2),
                gain=round(q.gain * 100, 1),
                status=note,
                i=data(
                    a[(a.year != 100) & (a.band != "4V")], "t primary secondary e1 e2"
                ),
                t=data(b, "t response error sector"),
            )
        )
    out = (
        Path("atlas.template")
        .read_text()
        .replace("DATA_HERE", json.dumps(z, separators=(",", ":"), allow_nan=False))
    )
    Path("../../docs/depth.html").write_text(out)


if __name__ == "__main__":
    build()
