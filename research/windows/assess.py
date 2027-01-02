from fields import *


def read():
    d = pd.read_csv("leads.csv").merge(pd.read_csv("fields.csv"))
    d["known"] = d.jur | d.note.fillna("").str.contains("transient", case=False)
    d["clean"] = (
        (d.fracIn >= 0.85)
        & (d.fracOut >= 0.85)
        & (d.nights >= 7)
        & (d.noct >= 10)
        & (d.purity >= 0.55)
        & (d.completeness >= 0.65)
        & (d.cycles >= 5)
        & (d.pMissing > 0.001)
        & (d.P < 50)
        & (d.off > 0)
        & (d.deepOff == 0)
    )
    return d


if __name__ == "__main__":
    d = read()
    print(d[d.clean].groupby(["known", "prev"]).size())
    print(
        d[d.clean & ~d.known][
            [
                "name",
                "P",
                "on",
                "off",
                "hits",
                "nights",
                "purity",
                "nIn",
                "seenIn",
                "note",
            ]
        ]
        .round(3)
        .head(34)
        .to_string(index=False)
    )
    print("missing veto", sum(d.pMissing < 0.0001))
    print(d.nIn.isna().sum())
