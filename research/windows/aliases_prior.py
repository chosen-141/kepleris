from literature import *

if __name__ == "__main__":
    ids = (
        pd.read_csv("identifiers.csv").id.str.replace(r"\s+", " ", regex=True).tolist()
    )
    ids.extend(
        [
            "TIC40344898",
            "J050939.74-685429.5",
            "050939.74-685429.5",
            "LMC-ECL-8817",
            "LMC-ECL-08817",
            "LH 31-1016",
            "OGLE-LMC-ECL-8817",
            "LMC-SC11 331582",
        ]
    )
    # The shared search writes prior.csv. Run in a temporary directory.
    import tempfile, os

    assert C.is_absolute()
    folder = Path.cwd()
    with tempfile.TemporaryDirectory() as temp:
        try:
            os.chdir(temp)
            scan(ids)
            d = pd.read_csv("prior.csv")
        finally:
            os.chdir(folder)
    d = pd.DataFrame({"query": ids}).merge(d, how="left", on="query")
    d["count"] = d["count"].fillna("unavailable")
    d.to_csv("alias_prior.csv", index=False)
    print(d[d["count"].astype(str) != "0"].head(10))
