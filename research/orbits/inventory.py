"""Consolidate immutable archive URLs and hashes, with reused products labelled."""

import hashlib
import json

from collect import K2, ROOT, D, K, O, pd


def products():
    sources = pd.concat(
        [pd.read_csv(k + ".csv") for k in ["sources", "pixel_sources", "tess"]]
    )
    old = pd.read_csv(ROOT.parent / "dynamics" / "products.csv")
    old = old[old.kic.eq(K) & old.file.str.endswith("llc.fits")]
    old = old[sources.columns]
    files = pd.concat([sources, old], ignore_index=True)
    lc = pd.read_csv("products.csv")
    p = pd.read_csv("pixel_coverage.csv").rename(
        columns={"quarter": "q", "cadences": "total"}
    )
    p["kic"] = K
    p["cadence"] = "TPF"
    p["quality_clean"] = p.retained
    table = pd.concat([lc, p], ignore_index=True).merge(
        files, how="left", on="file", validate="one_to_one"
    )
    table["new"] = ~table.file.isin(old.file)
    assert table.url.notna().all()
    table["mission"] = table.file.str.startswith("tess").map(
        {True: "TESS", False: "Kepler"}
    )
    table["tic"] = table.kic.map({K: 48031665, K2: 272279981})
    fields = [
        "file",
        "new",
        "kic",
        "tic",
        "mission",
        "cadence",
        "q",
        "total",
        "quality_clean",
        "retained",
        "url",
        "bytes",
        "sha256",
    ]
    table = table[fields].sort_values(["kic", "cadence", "q", "file"])
    table.to_csv("manifest.csv", index=False)
    return table


def references():
    refs = pd.concat(
        [
            pd.read_csv(ROOT.parent / "dynamics" / (k + ".csv"))
            for k in ["references", "sources", "literature"]
        ]
    )
    refs = refs[refs.file.isin(["972", "manifest.gz", "koi.csv", "tce.csv", "toi"])]
    refs.to_csv("prior.csv", index=False)
    cat = pd.read_csv(O / "koi.csv", low_memory=False)
    fields = [
        "kepid",
        "kepoi_name",
        "koi_disposition",
        "koi_pdisposition",
        "koi_score",
        "koi_period",
        "koi_time0bk",
        "koi_duration",
        "koi_depth",
        "koi_prad",
        "koi_srad",
        "koi_smass",
        "koi_ldm_coeff1",
        "koi_ldm_coeff2",
        "koi_comment",
        "koi_disp_prov",
        "koi_fpflag_nt",
        "koi_fpflag_ss",
        "koi_fpflag_co",
        "koi_fpflag_ec",
    ]
    cat[cat.kepid.isin([K, K2])][fields].to_csv("catalog.csv", index=False)
    ps = pd.read_csv(D / "star")
    ps[
        [
            "pl_name",
            "tic_id",
            "gaia_dr3_id",
            "pl_refname",
            "pl_orbper",
            "pl_orbpererr1",
            "pl_tranmid",
            "pl_tranmiderr1",
            "pl_trandur",
            "st_rad",
            "st_mass",
        ]
    ].to_csv("literature_periods.csv", index=False)
    records = []
    for file in sorted(
        list(D.glob("lit[0-9]"))
        + list(D.glob("q[0-9]"))
        + [D / "lafarga", D / "searchTOI"]
    ):
        info = json.loads(file.read_text())
        rows = info.get("results", [info])
        if not rows:
            records.append([file.name, 0, None, None, None])
        for r in rows:
            records.append(
                [file.name, len(rows), r["title"], r.get("doi"), r["ids"].get("arxiv")]
            )
    pd.DataFrame(records, columns=["file", "n", "title", "doi", "arxiv"]).to_csv(
        "papers.csv", index=False
    )


def catalog():
    table = products()
    references()
    counts = {}
    for (new, cad), g in table.groupby(["new", "cadence"]):
        counts[("new_" if new else "prior_") + cad] = {
            "files": len(g),
            "bytes": int(g.bytes.sum()),
            "cadences": int(g.total.sum()),
            "retained": int(g.retained.sum()),
        }
    print(counts)
    (ROOT / "counts.json").write_text(json.dumps(counts, indent=2) + "\n")


def check(table):
    for row in table.itertuples():
        p = (D if row.new else O) / row.file
        assert p.stat().st_size == row.bytes, row.file
        assert hashlib.sha256(p.read_bytes()).hexdigest() == row.sha256, row.file


if __name__ == "__main__":
    catalog()
    check(pd.read_csv("manifest.csv"))
