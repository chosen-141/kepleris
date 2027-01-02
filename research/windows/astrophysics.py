"""Catalogue parameters for the matched source. Model fits in blends merit caution."""

from context import *


def main():
    sid = 4661263169558499840
    ea = "https://gea.esac.esa.int/tap-server/tap/sync"
    sb = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
    qs = {
        "gaia_star": (
            ea,
            f"select source_id,parallax,parallax_error,pmra,pmdec,ruwe,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,radial_velocity,teff_gspphot,logg_gspphot,non_single_star,has_epoch_photometry from gaiadr3.gaia_source where source_id={sid}",
        ),
        "gaia_models": (
            ea,
            f"select source_id,teff_esphs,logg_esphs,vsini_esphs,spectraltype_esphs from gaiadr3.astrophysical_parameters where source_id={sid}",
        ),
        "optical": (
            sb,
            "SELECT TOP 1 b.main_id,f.B,f.V,f.R,f.I,f.J,f.H,f.K FROM basic AS b JOIN allfluxes AS f ON b.oid=f.oidref WHERE 1=CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',77.4156667,-68.9081944,0.00025))",
        ),
    }

    def work(k):
        host, q = qs[k]
        p = root / ("supp88_" + k)
        if not p.exists():
            x = requests.get(
                host,
                params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
                timeout=100,
            )
            print(k, x.status_code, x.text[:340], flush=True)
            if x.ok and "<" not in x.text[:60]:
                p.write_bytes(x.content)
        if p.exists():
            pd.read_csv(p, dtype=str).to_csv(k + ".csv", index=False)

    with cf.ThreadPoolExecutor(3) as pool:
        list(pool.map(work, qs))


if __name__ == "__main__":
    main()
