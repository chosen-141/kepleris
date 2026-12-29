"""Match the public Gaia–Kepler catalog to Gaia DR3 non-single star orbits."""

from fetch import C, fetch
import pandas as pd
from search import catalogs
from astropy.io import fits
from urllib.parse import urlencode

url = "https://users.flatironinstitute.org/~mbedell/gaia-kepler/kepler_dr3_1to1.fits"


def data():
    if not (C / "dr3.csv").exists():
        cat = catalogs()
        if not (C / "dr3").exists():
            fetch(("dr3", url))
        with fits.open(C / "dr3") as h:
            d = h[1].data
            m = np.isin(d["kepid"], cat.index)
            tab = pd.DataFrame(
                {
                    c: d[c][m].astype(
                        "int64"
                        if c in ["kepid", "source_id", "non_single_star"]
                        else float
                        if c != "phot_variable_flag"
                        else str
                    )
                    for c in [
                        "kepid",
                        "source_id",
                        "ruwe",
                        "parallax",
                        "non_single_star",
                        "ra_kic",
                        "dec_kic",
                        "phot_variable_flag",
                        "phot_g_mean_mag",
                        "kepler_gaia_ang_dist",
                        "radius",
                        "mass",
                        "teff",
                    ]
                }
            )
            tab.set_index("kepid", inplace=True)
            tab.to_csv(C / "dr3.csv")
    return pd.read_csv(C / "dr3.csv", index_col=0)


base = "https://gea.esac.esa.int/tap-server/tap/sync?"


def main():
    t = data()
    ids = t[t.non_single_star % 2 == 1].source_id
    q = {
        k: base
        + urlencode(
            dict(
                REQUEST="doQuery",
                LANG="ADQL",
                FORMAT="csv",
                QUERY="SELECT * FROM gaiadr3.nss_"
                + k
                + " WHERE source_id IN ("
                + ",".join(map(str, ids))
                + ")",
            )
        )
        for k in ["two_body_orbit", "acceleration_astro"]
    }
    rows = []
    for k, u in q.items():
        rows.append(fetch((k, u)))
        if (C / k).exists():
            f = pd.read_csv(C / k)
            r = f.merge(t.reset_index(), on="source_id", suffixes=("", "_single"))
            print(
                r[
                    ["kepid", "nss_solution_type", "ruwe", "parallax"]
                    + (
                        [
                            c
                            for c in [
                                "period",
                                "period_error",
                                "eccentricity",
                                "a_thiele_innes",
                            ]
                            if c in r
                        ]
                    )
                ].to_string(index=False)
            )
    pd.DataFrame([x for x in rows if x], columns=["name", "sha256", "url"]).to_csv(
        "nss_receipts.csv", index=False
    )


if __name__ == "__main__":
    main()
