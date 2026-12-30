"""Resolved Gaia astrometry, relative motion and band-dependent contamination."""

from data import *
import numpy as np, pandas as pd, json
from scipy.stats import chi2
from scipy.optimize import minimize_scalar
from photometry import clocks


def gaia():
    pair = pd.read_csv(C / "pair", dtype={"source_id": str}).sort_values(
        "phot_g_mean_mag"
    )
    fields = "source_id ra dec pmra pmdec parallax parallax_error pmra_error pmdec_error pmra_pmdec_corr parallax_pmra_corr parallax_pmdec_corr phot_g_mean_mag ruwe astrometric_params_solved phot_variable_flag".split()
    pair[fields].to_csv(D / "gaia_pair.csv", index=False, float_format="%.14g")
    bright, faint = list(pair.itertuples())

    # Exact projected separation is unnecessary on this 2 arcsec field.
    def offset(ra, dec):
        return 3600 * np.array(
            [(ra - bright.ra) * np.cos(np.deg2rad(bright.dec)), dec - bright.dec]
        )

    separation = offset(faint.ra, faint.dec)
    rho = np.linalg.norm(separation)
    gaia = (
        pd.read_csv(C / "gaia_field", sep="\t", comment="#", dtype=str).iloc[2:].copy()
    )
    dx, dy = offset(
        gaia.RA_ICRS.astype(float).to_numpy(), gaia.DE_ICRS.astype(float).to_numpy()
    )
    gaia["dist_as"] = np.hypot(dx, dy)
    gaia.sort_values("dist_as").head(20).to_csv(
        D / "local_gaia.csv", index=False, float_format="%.8g"
    )
    d = np.array(
        [
            faint.parallax - bright.parallax,
            faint.pmra - bright.pmra,
            faint.pmdec - bright.pmdec,
        ]
    )
    cov = np.zeros((3, 3))
    for star in (bright, faint):
        err = np.array([star.parallax_error, star.pmra_error, star.pmdec_error])
        r = np.eye(3)
        r[0, 1] = r[1, 0] = star.parallax_pmra_corr
        r[0, 2] = r[2, 0] = star.parallax_pmdec_corr
        r[1, 2] = r[2, 1] = star.pmra_pmdec_corr
        cov += np.outer(err, err) * r
    # Conditional on a shared parallax. Correlated Gaia PM and parallax errors matter.
    correction = cov[1:, 0] / cov[0, 0]
    conditional = d[1:] - correction * d[0]
    ccov = cov[1:, 1:] - np.outer(correction, cov[0, 1:])
    precision = np.linalg.inv(ccov)
    fac = 4.74047 / bright.parallax
    pm = np.linalg.norm(d[1:])
    dist = 1000 / bright.parallax
    size = dist * rho
    local = (
        (gaia.dist_as > 5) & (gaia.Gmag.astype(float) <= faint.phot_g_mean_mag + 1e-5)
    ).sum()
    basic = dict(
        separation_as=rho,
        pa_deg=np.degrees(np.arctan2(*separation)) % 360,
        projected_au=size,
        distance_pc=dist,
        delta_G=faint.phot_g_mean_mag - bright.phot_g_mean_mag,
        dparallax_mas=d[0],
        dparallax_se=np.sqrt(cov[0, 0]),
        pm_mas_yr=pm,
        vperp_kms=fac * pm,
        conditional_vperp=fac * np.linalg.norm(conditional),
        conditional_se_vperp=fac
        * np.sqrt(conditional @ ccov @ conditional)
        / np.linalg.norm(conditional),
        local_n=int(local),
        field_n=len(gaia),
        uniform_field_chance=1 - np.exp(-local * rho**2 / (180**2 - 5**2)),
    )
    tests = []
    for mass in (1.0, 1.25, 1.5, 1.75, 2.0):
        speed = 42.1219 * np.sqrt(mass / size)

        def score(theta):
            u = conditional - (speed / fac) * np.array([np.cos(theta), np.sin(theta)])
            return u @ precision @ u

        values = min(
            minimize_scalar(score, bounds=(a, a + np.pi / 4), method="bounded").fun
            for a in np.arange(0, 2 * np.pi, np.pi / 4)
        )
        if fac * np.linalg.norm(conditional) < speed:
            values = 0
        stat = d[0] ** 2 / cov[0, 0] + values
        tests.append(
            dict(
                total_msun=mass,
                v_escape_kms=speed,
                min_chi2=stat,
                chi2_3_bound=chi2.sf(stat, 3),
            )
        )
    pd.DataFrame([basic]).to_csv(
        D / "pair_metrics.csv", index=False, float_format="%.10g"
    )
    pd.DataFrame(tests).to_csv(D / "binding.csv", index=False, float_format="%.9g")
    print(basic, tests[2])
    n = pd.read_csv(D / "../k192/neighbor.csv").iloc[0]
    rows = []
    for band, contrast in [("Gaia_G", basic["delta_G"]), ("LP600", n.dmag)]:
        ratio = 10 ** (-0.4 * contrast)
        for k, (_, _, _, dep) in clocks.items():
            rows.append(
                dict(
                    band=band,
                    dmag=contrast,
                    flux_ratio=ratio,
                    signal=k,
                    assumed_blended_ppm=dep,
                    required_eclipse_percent=0.0001 * dep * (1 + ratio) / ratio,
                )
            )
    pd.DataFrame(rows).to_csv(D / "dilution.csv", index=False, float_format="%.9g")


def references():
    from calibration import context
    from urllib.parse import parse_qs, urlsplit

    result = []
    for n, url in context():
        if not n.startswith("paper") or not (C / n).exists():
            continue
        j = json.loads((C / n).read_text())
        for hit in j["results"] or [{}]:
            result.append(
                dict(
                    file=n,
                    query=parse_qs(urlsplit(url).query)["search"][0],
                    hits=j["meta"]["count"],
                    **hit,
                )
            )
    pd.DataFrame(result).to_csv(D / "searches.csv", index=False)
    rows = pd.read_csv(C / "nasa")
    print("PS rows", len(rows), set(rows.pl_name))
    rows.groupby("pl_name").agg(
        n=("pl_name", "size"),
        min_period=("pl_orbper", "min"),
        max_period=("pl_orbper", "max"),
    ).to_csv(D / "nasa_ps.csv")


if __name__ == "__main__":
    gaia()
    references()
