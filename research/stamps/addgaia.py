"""Focused DR3 astrometric errors and consistency checks for sources under review."""

from localize import *


def obtain():
    s = (
        pd.read_csv("positions.csv", dtype={"source_id": str})
        .query("q==1")
        .merge(pd.read_csv("literature6791.csv", dtype={"paper_gaia": str}))
    )
    s = s[s.label.isin(["6791-02", "6791-06", "6791-29", "6791-39", "6791-42"])]
    query = (
        f"""SELECT source_id,ra,ra_error,dec,dec_error,pmra,pmra_error,pmdec,pmdec_error,phot_g_mean_mag,bp_rp,parallax,parallax_error,ruwe,duplicated_source,phot_variable_flag,ipd_frac_multi_peak,visibility_periods_used,astrometric_params_solved,phot_bp_rp_excess_factor,teff_gspphot,logg_gspphot,distance_gspphot,ag_gspphot FROM gaiadr3.gaia_source WHERE """
        + " OR ".join(
            f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra:.8f},{r.dec:.8f},0.0015))"
            for r in s.itertuples()
        )
    )
    import requests

    r = requests.get(
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params=dict(REQUEST="doQuery", FORMAT="csv", LANG="ADQL", QUERY=query),
        timeout=120,
    )
    r.raise_for_status()
    assert r.text.startswith("source_id")
    (root / "cones").write_bytes(r.content)
    V = pd.read_csv(root / "cones", dtype={"source_id": str})
    cross(V, s, "6791", "field", ["label"])
    V.sort_values(["label", "field_arcsec"]).to_csv("gaia.csv", index=False)


if __name__ == "__main__":
    obtain()
