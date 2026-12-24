"""Conditional radiated-energy scales for the visually inspected, localized TESS pulses."""

from pathlib import Path
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.io.votable import parse_single_table
from astropy import constants as c
from archive import acquire, urls
import hashlib, sys

BASE = Path(__file__).resolve().parent


def surface(aa, T):
    # pi times Planck radiance in erg/s/cm^2/Angstrom.
    lam = aa * 1.0e-8
    return (
        1e-8
        * 2
        * np.pi
        * c.h.cgs.value
        * c.c.cgs.value**2
        / lam**5
        / np.expm1(c.h.cgs.value * c.c.cgs.value / (lam * c.k_B.cgs.value * T))
    )


def main(cache):
    acquire(cache)
    cal = fits.getdata(cache / "vega.fits")
    x, v = np.loadtxt(cache / "tess.txt", delimiter=",", skiprows=7, unpack=True)
    vo = parse_single_table(cache / "tess.xml").array
    bands = {
        "HEASARC_photon": (x * 10, v * x),
        "HEASARC_energy": (x * 10, v),
        "SVO_energy": (vo["Wavelength"].data, vo["Transmission"].data),
    }
    stars = BASE.parent / "coolstars"
    sources = pd.read_csv(stars / "cohort.csv").set_index("tic")
    measures = pd.concat(
        [
            pd.read_csv(stars / "amplitudes.csv").rename(
                columns={"pre_minutes": "start"}
            ),
            pd.read_csv(stars / "extension/flares.csv"),
        ]
    )
    data = []
    for profile, (aa, wt) in bands.items():
        vega = np.interp(aa, cal["WAVELENGTH"], cal["FLUX"])

        def band(F):
            return np.trapezoid(F * wt, aa)

        # Second stellar scale using the TIC radius and temperature under an idealized continuum.
        for r in measures[
            measures.tic.isin([197960398, 124494465, 129740457, 129764950])
        ].itertuples():
            star = sources.loc[r.tic]
            pc = 1000 / star.plx
            observed = (
                4
                * np.pi
                * (pc * c.pc.cgs.value) ** 2
                * band(vega)
                * 10 ** (-0.4 * star.Tmag)
            )
            stellar = (
                4
                * np.pi
                * (star.rad * c.R_sun.cgs.value) ** 2
                * band(surface(aa, star.Teff))
            )
            for temp in [6000, 9000, 12000, 15000]:
                correction = c.sigma_sb.cgs.value * temp**4 / band(surface(aa, temp))
                for mins in [30, 60, 120]:
                    sec = getattr(r, f"PDCSAP_FLUX_ED{mins}_s")
                    data.append(
                        [
                            r.tic,
                            r.btjd,
                            pc,
                            profile,
                            r.start,
                            mins,
                            temp,
                            sec,
                            observed * correction * sec,
                            stellar * correction * sec,
                        ]
                    )
    R = pd.DataFrame(
        data,
        columns=[
            "tic",
            "btjd",
            "pc",
            "profile",
            "pre",
            "minutes",
            "temp",
            "ed_s",
            "vega_erg",
            "stellar_erg",
        ],
    )
    R.to_csv(BASE / "scales.csv", index=False, float_format="%.11g")
    prior = R.query(
        'pre==60 and minutes==60 and temp==9000 and profile=="HEASARC_photon"'
    )
    print(prior.to_string(index=False))
    print(
        R.query("minutes==60")
        .groupby("tic")[["vega_erg", "stellar_erg"]]
        .agg(["min", "max"])
    )
    pd.DataFrame(
        [
            [name, hashlib.sha256((cache / name).read_bytes()).hexdigest(), url]
            for name, url in urls.items()
            if (cache / name).exists()
        ],
        columns=["file", "sha256", "url"],
    ).to_csv(BASE / "calibrations.csv", index=False)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
