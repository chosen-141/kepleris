import json

from collect import D, fetch, record, urlencode


def queries():
    v = {}
    for key in [
        "q1_q17_dr25_koi",
        "q1_q17_dr25_sup_koi",
        "q1_q17_dr24_koi",
        "q1_q16_koi",
        "koifpp",
        "cumulative",
    ]:
        v[key] = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urlencode(
            {"query": f"select * from {key} where kepid=11013201", "format": "csv"}
        )
    v["fop"] = (
        "https://exofop.ipac.caltech.edu/tess/download_target.php?id=48031665&json"
    )
    v["nefop"] = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urlencode(
        {"query": "select * from toi where tid=48031665", "format": "csv"}
    )
    v["neacat"] = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urlencode(
        {
            "query": "select table_name,description from TAP_SCHEMA.tables",
            "format": "csv",
        }
    )
    v["raven.pdf"] = "https://arxiv.org/pdf/2603.22597"
    v["raven_meta"] = (
        "https://api.datacite.org/dois?query=creators.name:Lafarga%20AND%20titles.title:raven"
    )
    v["montable"] = "https://cdsarc.cds.unistra.fr/ftp/J/ApJ/822/86/ReadMe"
    v["gaiaDR3"] = "https://gea.esac.esa.int/tap-server/tap/sync?" + urlencode(
        {
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "QUERY": "SELECT * FROM gaiadr3.gaia_source WHERE source_id=2119765376479083264",
        }
    )
    v["eb"] = "https://keplerebs.villanova.edu/search_results.cfm?KIC=11013201"
    for i, q in enumerate(
        [
            '"K00972.02"',
            '"KOI 972.02"',
            '"11013201" AND "Kepler"',
            '"KOI-972.02" AND "planet"',
            '"TIC 48031665" AND "7.82"',
            '"KOI-972" AND "KOI"',
            '"972.02" AND "transit" AND "Kepler"',
        ]
    ):
        v[f"litnew{i}"] = "https://api.openalex.org/works?" + urlencode(
            {"search": q, "per-page": 40, "select": "doi,title,ids,publication_year"}
        )
    return v


if __name__ == "__main__":
    u = queries()
    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(fetch, u.items()))
    record(u, "literature.csv")
    for k in u:
        if k.startswith("litnew") and (D / k).exists():
            print(k, [t["title"] for t in json.loads((D / k).read_text())["results"]])
