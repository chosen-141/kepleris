"""Independent Gaia astrometry and searches for a wide pair or Kepler stellar rotation period."""

from data import *


def queries():
    for i, k in enumerate(
        [
            "I/355/gaiadr3",
            "J/MNRAS/506/2269",
            "J/ApJS/255/19",
            "J/ApJ/872/161",
            "J/AJ/154/245",
            "J/MNRAS/506/2269/catalog",
            "I/350/gaiaedr3",
            "I/345/gaia2",
            "II/246/out",
        ]
    ):
        yield (
            "field" + str(i),
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
            + urlencode(
                {
                    "-source": k,
                    "-c": "287.91791 +45.592869",
                    "-c.rs": 5,
                    "-out.all": "",
                    "-out.max": 100,
                }
            ),
        )
    query = "SELECT * FROM gaiadr3.gaia_source WHERE source_id IN (2130243550494676480,2130243550490848384)"
    yield (
        "pair",
        "https://gea.esac.esa.int/tap-server/tap/sync?"
        + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)),
    )


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(fetch, queries()))
