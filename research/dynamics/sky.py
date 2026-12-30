"""Supplemental ephemerides, archival photometry and contamination data."""

from urllib.parse import urlencode

import pandas as pd

from obtain import ROOT, receipts, retrieve


def sources():
    u = {}
    for t in ["catalogs", "references"]:
        for r in pd.read_csv(ROOT.parent / "newplanets" / (t + ".csv")).itertuples():
            if r.file in ["toi", "tce.csv"]:
                u[r.file] = r.url
    u["gaiadr3"] = "https://gea.esac.esa.int/tap-server/tap/sync?" + urlencode(
        {
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "QUERY": "SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,parallax,phot_variable_flag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',282.0004201,48.5422560,0.017))",
        }
    )
    u["sectors"] = (
        "https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=282.0004201&dec=48.5422560"
    )
    query = "SELECT TOP 300 obs_id,access_url,obs_collection,target_name,t_min,t_max FROM ivoa.obscore WHERE 1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',282.0004201,48.5422560,0.001)) AND dataproduct_type='timeseries'"
    u["mast"] = "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync?" + urlencode(
        {"request": "doQuery", "lang": "ADQL", "format": "csv", "query": query}
    )
    u["star"] = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urlencode(
        {"query": "select * from ps where hostname='TOI-4588'", "format": "csv"}
    )
    u["simbad"] = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync?" + urlencode(
        {
            "request": "doQuery",
            "lang": "ADQL",
            "format": "csv",
            "query": "SELECT main_id,otype,ra,dec FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',282.0004201,48.5422560,0.01))",
        }
    )
    for i, q in enumerate(
        [
            '"TOI-4588"',
            '"KOI-972.02"',
            '"KOI-972"',
            '"TIC 48031665"',
            '"Kepler-1050" AND "transit"',
        ]
    ):
        u[f"lit{i}"] = "https://api.openalex.org/works?" + urlencode(
            {
                "search": q,
                "per-page": 35,
                "select": "doi,title,publication_year,ids,open_access",
            }
        )
    return u


if __name__ == "__main__":
    u = sources()
    retrieve(u)
    receipts(u, "literature.csv")
