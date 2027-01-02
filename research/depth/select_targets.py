from rank import *


def audit():
    z = pd.read_csv(C / "ranking.csv", keep_default_na=False)
    z["known"] = z.jur | z.note.str.contains("transient")
    ok = (
        (z.strength >= 5)
        & (z["compare"] == 13)
        & (abs(z.delta) < 0.016)
        & (abs(z.ell) < 0.012)
    )
    for j, k in [("1", "width"), ("2", "width2")]:
        ratio = z["free" + j] / z["dd" + j]
        ok &= (
            (abs(z["shift" + j]) < 0.4 * z[k])
            & (z[k].between(0.012, 0.055))
            & ratio.between(0.55, 1.60)
            & (abs(z["dd" + j]) > 0.018)
            & (z["rel" + j] * z["dd" + j] > 0)
        )
    z["pass_I"] = ok
    z["selected"] = ok & (z.known | (z.note == ""))
    z.to_csv(C / "audit.csv", index=False)
    a = z[z.selected].copy()
    a.to_csv("targets.csv", index=False, float_format="%.8g")
    print(a.known.value_counts())
    print(
        a[~a.known][["name", "old", "P", "dd1", "dd2", "strength"]]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    audit()
