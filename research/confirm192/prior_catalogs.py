"""Cross-check local 31–45 day leads against five frozen catalog extracts from the original survey."""

from data import *
import pandas as pd, numpy as np, io


def hydrate():
    files = []
    for table in ["catalogs", "references"]:
        for r in rows(D / f"../newplanets/{table}.csv"):
            n = r["file"]
            if n not in ("koi.csv", "tce.csv", "ps", "toi", "variables"):
                continue
            prior = Path(os.getenv("P", "")) / n
            if not (C / n).exists() and prior.is_file():
                os.link(prior, C / n)
            files.append(r)
    if not (D / "inputs" / "crossmatches.csv").exists():
        save(D / "inputs" / "crossmatches.csv", files, ["file", "url", "sha256"])


def main():
    hydrate()
    eb = pd.read_csv(
        io.StringIO((C / "variables").read_text().split("#Table")[1]),
        skiprows=1,
        comment="#",
        sep="\t",
        dtype=str,
    ).iloc[2:]
    tables = [
        (
            "KOI",
            pd.read_csv(C / "koi.csv", low_memory=False),
            "kepid",
            "koi_period",
            "ra",
            "dec",
        ),
        (
            "TCE",
            pd.read_csv(C / "tce.csv", low_memory=False),
            "kepid",
            "tce_period",
            "ra",
            "dec",
        ),
        ("Kirk", eb, "KIC", "Per", "_RA", "_DE"),
        ("PS", pd.read_csv(C / "ps"), "pl_name", "pl_orbper", "ra", "dec"),
        ("TOI", pd.read_csv(C / "toi"), "toi", "pl_orbper", "ra", "dec"),
    ]
    stars = pd.read_csv(D / "controls.csv").set_index("kepid")
    events = pd.read_csv(D / "artifact_events.csv")
    records = []
    for k in [9145984, 9145817, 9146204, 9210020, 9209807]:
        x = stars.loc[k]
        data = events[events.kic == k]
        p = np.polyfit(data.n, data.mid, 1)[0]
        for name, t, idkey, pkey, rkey, dkey in tables:

            def vals(key):
                return pd.to_numeric(t[key], errors="coerce").to_numpy()

            ra = vals(rkey)
            dec = vals(dkey)
            H = (
                np.sin(np.deg2rad(dec - x.dec) / 2) ** 2
                + np.cos(np.deg2rad(dec))
                * np.cos(np.deg2rad(x.dec))
                * np.sin(np.deg2rad(ra - x.ra) / 2) ** 2
            )
            sep = np.rad2deg(2 * np.arcsin(np.sqrt(np.clip(H, 0, 1)))) * 3600
            ratio = vals(pkey) / p
            alt = np.zeros(len(t), bool)
            for r in [1 / 4, 1 / 3, 1 / 2, 2 / 3, 1, 1.5, 2, 3, 4]:
                alt |= np.abs(ratio / r - 1) < 0.002
            i = np.nanargmin(sep)
            matches = (
                int(np.sum(vals(idkey) == k))
                if name in ("KOI", "TCE", "Kirk")
                else None
            )
            records.append(
                dict(
                    kic=k,
                    days=p,
                    catalog=name,
                    entries=len(t),
                    id_matches=matches,
                    within_60as=np.sum(sep <= 60),
                    nearest=t.iloc[i][idkey],
                    distance_as=sep[i],
                    nearest_period=vals(pkey)[i],
                    near_aliases_1deg=np.sum(alt & (sep <= 3600)),
                    near_period_1deg=np.sum(
                        (np.abs(ratio - 1) < 0.002) & (sep <= 3600)
                    ),
                )
            )
    pd.DataFrame(records).to_csv(
        D / "catalog_match.csv", index=False, float_format="%.9g"
    )


if __name__ == "__main__":
    main()
