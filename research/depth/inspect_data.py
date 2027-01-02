from screen import *


def sample():
    d = pd.read_csv(C / "depth.csv").set_index("name").join(catalog())
    d["jur"] = d.old.isin(Path("jur.txt").read_text().split())
    d["db"] = d.b1 - d.b0
    return d


if __name__ == "__main__":
    d = sample()
    print(len(d), d.jur.sum(), (d["rank"] > 3).sum())
    print(
        d.head(35)[["P", "p0", "p1", "s0", "s1", "db", "rank", "jur", "note"]]
        .round(3)
        .to_string()
    )
