"""Test the dominant TIC matches against Gaia DR3 and look for unresolved-source warnings."""

import requests, pandas as pd, numpy as np
from pathlib import Path
import sys, hashlib


def run(cache):
    field = pd.read_csv("../coolstars/cohort.csv")
    ids = [197960398, 124494465, 129740457, 129764950]
    S = field[field.tic.isin(ids)]
    cond = " OR ".join(
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{p.ra},{p.dec},0.006))"
        for p in S.itertuples()
    )
    query = (
        "SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,parallax,parallax_error,ruwe,ipd_frac_multi_peak,duplicated_source,non_single_star,phot_variable_flag,teff_gspphot FROM gaiadr3.gaia_source WHERE "
        + cond
    )
    p = cache / "gaia"
    if not p.exists():
        r = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params=dict(REQUEST="doQuery", LANG="ADQL", QUERY=query, FORMAT="csv"),
            timeout=100,
        )
        r.raise_for_status()
        p.write_bytes(r.content)
    a = pd.read_csv(p, dtype={"source_id": str})
    print(hashlib.sha256(p.read_bytes()).hexdigest())
    out = []
    for row in S.itertuples():
        d = (
            np.hypot((a.ra - row.ra) * np.cos(np.deg2rad(row.dec)), a.dec - row.dec)
            * 3600
        )
        v = a[d < 21.5].copy()
        v["tic"] = row.tic
        v["d"] = d
        out.append(v.sort_values("d"))
    pd.concat(out).to_csv("gaia_sources.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
