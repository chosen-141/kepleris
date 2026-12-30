"""Illustrative host-dependent transit scales for the KIC 9145984 trial."""

from data import *
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.constants import R_sun, R_earth, au


def main():
    path = C / "kepler_dr3_1to1.fits"
    url = (
        "https://users.flatironinstitute.org/~mbedell/gaia-kepler/kepler_dr3_1to1.fits"
    )
    if not path.exists():
        assert fetch((path.name, url))
    refs = rows(D / "inputs/crossmatches.csv")
    if path.name not in [r["file"] for r in refs]:
        refs.append(
            dict(
                file=path.name,
                url=url,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            )
        )
        save(D / "inputs/crossmatches.csv", refs, ["file", "url", "sha256"])
    with fits.open(path) as hd:
        d = hd[1].data
        mask = d["kepid"] == 9145984
        assert mask.sum() == 1
        r = d[mask][0]
        assert r["source_id"] == 2130243378695971072
        keys = "source_id kepid parallax parallax_error phot_g_mean_mag bp_rp ruwe non_single_star r_med_geo r_lo_geo r_hi_geo r_med_photogeo teff_gspphot logg_gspphot distance_gspphot ag_gspphot teff logg mass radius radius_err1 radius_err2".split()
        model = {name: r[name] for name in keys}
    pd.DataFrame([model]).to_csv(D / "host5984.csv", index=False)
    p = pd.read_csv(D / "profile5984.csv").iloc[0]
    m_abs = (
        model["phot_g_mean_mag"]
        - model["ag_gspphot"]
        - 5 * np.log10(model["r_med_geo"] / 10)
    )
    # Equal G-band surface brightness to the Sun is only a sensitivity assumption.
    host = [
        ("DR25", model["mass"], model["radius"]),
        ("logg_Gaia_1", 1.0, np.sqrt(10 ** (4.438 - model["logg_gspphot"]))),
        ("logg_Gaia_1p2", 1.2, np.sqrt(1.2 * 10 ** (4.438 - model["logg_gspphot"]))),
        ("equal_G_surface_brightness", 1.2, 10 ** (0.2 * (4.67 - m_abs))),
    ]
    table = []
    for tag, m, r in host:
        a = (m * (p.period / 365.25) ** 2) ** (1 / 3)
        ar = a * (au / R_sun).value / r
        k = np.sqrt(p.depth * 1e-6)
        tau = p.period * 24 / np.pi
        s2 = np.sin(p.hours / tau) ** 2
        b = np.sqrt(((1 + k) ** 2 - s2 * ar**2) / (1 - s2))
        table.append(
            dict(
                model=tag,
                Msun=m,
                Rsun=r,
                k=k,
                a_au=a,
                a_over_R=ar,
                Rp_proxy_earth=k * r * (R_sun / R_earth).value,
                central_hr=tau * np.arcsin((1 + k) / ar),
                min_full_hr=tau * np.arcsin(np.sqrt(4 * k / (ar**2 - (1 - k) ** 2))),
                implied_b=b,
                full_possible=bool(b <= 1 - k),
            )
        )
    pd.DataFrame(table).to_csv(D / "geometry5984.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    main()
