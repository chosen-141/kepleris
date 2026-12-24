"""Build compact evidence tables from the retained survey stages."""

from pathlib import Path
import pandas as pd, numpy as np
import json
from download import root


def export():
    sr = []
    cases = []
    dips = []
    for field in ("6791", "6819"):
        a = pd.read_csv(root / (field + "audit.csv"), dtype={"source_id": str})
        r = pd.read_csv(root / (field + "raw1.csv"))
        m = pd.read_csv(root / (field + "freeze.csv"), dtype={"source_id": str})
        r.insert(0, "field", field)
        r = r.merge(
            a[["tile", "x0", "y0", "selected", "eligible"]],
            how="left",
            on=["tile", "x0", "y0"],
        )
        r = r.merge(
            m[["tile", "x0", "y0", "label"]], how="left", on=["tile", "x0", "y0"]
        )
        sr.append(r)
        cases.append(m)
        b = pd.read_csv(root / (field + "boxes.csv"))
        b.insert(0, "field", field)
        dips.append(b.drop(columns=["Index"]))
    pd.concat(sr).to_csv("periodic.csv", index=False, float_format="%.8g")
    pd.concat(cases).to_csv("shortlist.csv", index=False, float_format="%.10g")
    pd.concat(dips).to_csv("boxes.csv", index=False, float_format="%.8g")
    T = pd.read_csv("tiles.csv")
    s = pd.read_csv("validation.csv")
    stats = pd.read_csv("frequencies.csv").query("k==2")
    n = pd.read_csv("priority/hosts.csv", dtype=str)
    L = pd.read_csv(
        "literature6791.csv", dtype={"gaia_nearest": str, "paper_gaia": str}
    )
    rows = []
    for label, S in s.groupby("label"):
        f = stats[stats.label == label].iloc[0]
        p = L[L.label == label].iloc[0]
        z = pd.read_csv("planets.csv").set_index("label").loc[label]
        column = {
            "6791-02": "V522 Lyr, conflicting positions",
            "6791-06": "V691 Lyr, Gaia G confirms variability",
            "6791-29": "09831_9, ground position agrees",
            "6791-39": "07483_9, ground position agrees",
            "6791-42": "unresolved displacement, no secure second ID",
        }
        rows.append(
            dict(
                label=label,
                kic=int(f.kic),
                ra=z.ra,
                dec=z.dec,
                quarters=",".join(map(str, S.q)),
                cycles_d=2 / f.period,
                trial_period_d=f.period,
                conditional_err_d=f.err_day,
                published_gaia=p.paper_gaia,
                alternative_gaia=p.gaia_nearest if label != "6791-42" else None,
                median_sep_published_as=S.sep_pub.median(),
                median_sep_alternative_as=S.sep_near.median()
                if label != "6791-42"
                else None,
                assessment=column[label],
            )
        )
    pd.DataFrame(rows).to_csv("candidates.csv", float_format="%.11g", index=False)
    Path("candidates.json").write_text(json.dumps(rows, indent=2) + "\n")
    print(
        "pixel series",
        T.npix.sum(),
        "total",
        sum(T.npix * T.ntime),
        "Q1",
        sum((T.npix * T.ntime)[T.q == 1]),
        "bytes",
        T.bytes.sum(),
    )
    print("seeds", sum(map(len, sr)), sum(map(len, cases)), sum(map(len, dips)))
    print("individual quarters", T.groupby("q").ntime.agg(["size", "sum"]).to_dict())
    print("IRIS", pd.read_csv("iris_spectra.csv").n.sum())


if __name__ == "__main__":
    export()
