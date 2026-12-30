"""Field catalog, instrumental point responses and related reports."""

from data import *
from urllib.parse import quote

base = "https://archive.stsci.edu/missions/kepler/fpc/prf/"


def profiles():
    for m in (8, 12, 14, 18):
        f = f"kplr{m:02d}.2_2011265_prf.fits"
        yield f, base + f


def context():
    query = "SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,parallax,phot_variable_flag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',287.91791,45.592869,0.05)) AND phot_g_mean_mag<20"
    yield (
        "gaia",
        "https://gea.esac.esa.int/tap-server/tap/sync?"
        + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)),
    )
    for name in ["J/ApJS/224/2", "B/vsx/vsx", "J/AJ/164/50"]:
        yield (
            "viz" + name.split("/")[-1],
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
            + urlencode(
                {
                    "-source": name,
                    "-c": "287.91791 +45.592869",
                    "-c.rs": 180,
                    "-out.max": 100,
                }
            ),
        )
    for i, q in enumerate(
        [
            '"Kepler-192" "33.339"',
            '"KOI-584" "33.34"',
            '"9146018" "33.34"',
            '"KOI 584" additional transits',
            '"K00584" planets',
            '"Kepler 192" planet candidate',
            '"9146018" "transit"',
            '"Kepler-192" "transit timing"',
            '"Kepler-192" "37.777"',
            '"Kepler-192" "transit-like"',
            '"9146018" planet transit',
            '"Kepler-192" "planet candidates"',
            '"Kepler-192" "Kepler-192 e"',
        ]
    ):
        yield (
            "paper" + str(i),
            "https://api.openalex.org/works?"
            + urlencode(
                {"search": q, "per-page": 50, "select": "doi,title,publication_year"}
            ),
        )
    yield "exo", "https://exofop.ipac.caltech.edu/tess/target.php?id=158626833&json"
    yield (
        "nasa",
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?"
        + urlencode(
            {
                "query": "select pl_name,pl_orbper,pl_tranmid,pl_trandur,pl_rade,st_mass,st_rad,pl_refname from ps where hostname='Kepler-192'",
                "format": "csv",
            }
        ),
    )


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(fetch, list(profiles()) + list(context())))
