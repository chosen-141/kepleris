"""One row per selected object, with the outcome of every check."""

from validate import *


def table(k):
    return pd.read_csv(k + ".csv")


def summary():
    d = table("targets")
    v = table("validation")
    p = table("prediction")
    b = table("breaks")
    b = b[b.omitted != -999].groupby("name").sum()
    b["breakGain"] = 1 - b.broken / b.straight
    g = table("trend")
    z = d[["name", "known", "P", "dd1", "dd2"]].copy()
    for x in [
        v[v.band == "4V"][["name", "strict", "z", "pNight", "flexZ"]],
        p[p.band == "4V"][["name", "gain"]],
        table("tails")[["name", "low", "central", "high"]],
        table("endpoints")[["name", "support", "signedZ", "apZ"]],
        g[g["sample"] == "extra"][
            ["name", "n", "slope", "minSlope", "maxSlope", "minAp", "maxAp"]
        ],
        b[["breakGain"]].reset_index(),
        table("crowding")[["name", "nextArcsec", "ratio21"]],
    ]:
        z = z.merge(x, on="name", how="left", validate="1:1")
    z["stable"] = ((z.minSlope > 0) & (z.minAp > 0)) | (
        (z.maxSlope < 0) & (z.maxAp < 0)
    )
    z.to_csv("evidence.csv", index=False, float_format="%.6g")
    print(
        z[z.stable | z.strict | z.support.eq(True)][
            [
                "name",
                "known",
                "strict",
                "gain",
                "support",
                "stable",
                "slope",
                "breakGain",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print("support", z.support.eq(True).sum(), "stable", z.stable.sum())
    a = pd.read_csv(C / "audit.csv")
    a[
        [
            "name",
            "rank",
            "score",
            "strength",
            "known",
            "selected",
            "note",
            "compare",
            "dd1",
            "dd2",
            "free1",
            "free2",
            "delta",
            "ell",
            "width",
            "width2",
            "shift1",
            "shift2",
            "rel1",
            "rel2",
        ]
    ].to_csv("refits.csv", index=False, float_format="%.5g")


if __name__ == "__main__":
    summary()
