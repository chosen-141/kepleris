"""Independent survey cutouts plus high-resolution follow-up references."""

from more import *
import json
from tess import SECT

center = {
    6521045: (291.3861294, 41.9901394),
    4067925: (294.2901043, 39.1268710),
    5005121: (289.9793241, 40.1427848),
}


def run():
    jobs = {}
    for k, (ra, dec) in center.items():
        sector = json.load(open(CACHE / "sectors"))["results"] if k == 6521045 else None
        for s in [int(a["sector"]) for a in sector] if sector is not None else SECT[k]:
            f = f"{k}s{s}.fits"
            if f not in more:
                jobs[f] = (
                    "https://mast.stsci.edu/tesscut/api/v0.1/astrocut?"
                    + urlencode(dict(ra=ra, dec=dec, sector=s, x=11, y=11, units="px"))
                )
    for i, q in enumerate(
        [
            '"KOI-41" companion imaging Lillo',
            '"Kepler-100" companion Furlan imaging',
            '"6521045" "389"',
            '"KOI-41" "single transit"',
        ]
    ):
        jobs[f"oa{3 + i}"] = "https://api.openalex.org/works?" + urlencode(
            {"search": q, "per-page": 25, "select": "doi,title,publication_year"}
        )

    def process(pair):
        f, u = pair
        return astrocut(CACHE / f, u) if f.endswith("fits") else one(pair)

    with ThreadPoolExecutor(2) as pool:
        list(pool.map(process, jobs.items()))
    pd.DataFrame(
        [
            [n, u, digest(CACHE / n) if (CACHE / n).exists() else "failed"]
            for n, u in jobs.items()
        ],
        columns=["file", "url", "sha256"],
    ).to_csv("beyond.csv", index=False)


if __name__ == "__main__":
    run()
