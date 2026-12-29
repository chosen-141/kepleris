"""Fixed Kepler ephemeris, CFHT product selection and time conversion."""

import os
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

cache = Path(os.getenv("RESOLVE", "cache"))
ra, dec = 290.217616834, 37.857683969
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.utils import iers

iers.conf.auto_download = False
R = pd.read_csv("../stamps/frequencies.csv").query('label=="6791-42" and k==2').iloc[0]


def bary(mjd, site=(-155.468, 19.826, 4204)):
    t = Time(
        mjd, scale="utc", format="mjd", location=EarthLocation.from_geodetic(*site)
    )
    return (t.tdb + t.light_travel_time(SkyCoord(ra, dec, unit="deg"))).jd - 2454833


def phase(bk):
    return ((bk - 850) * 2 * R.f_ref + R.phase_at_850) % 1


def table():
    t = pd.read_csv(cache / "nonTESS")
    t = t[
        t.access_url.str.endswith("p")
        & t.instrument_name.isin(["MegaPrime", "CFH12K MOSAIC"])
    ]
    t = t[t.t_exptime >= 25].copy()
    t["bk"] = bary(t.t_min.values + t.t_exptime.values / 172800)
    t["phase"] = phase(t.bk)
    t["id"] = t.obs_id + "p"
    t["offset"] = abs(t.phase - 0.5)
    t["wave"] = np.round(t.em_min * 1e9)
    return t.sort_values("offset")
