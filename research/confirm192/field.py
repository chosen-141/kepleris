"""Gaia cone, stellar rotation and literature table checks via VizieR."""

from data import *


def catalogs():
    for key, table in [
        ("gaia_field", "I/355/gaiadr3"),
        ("rotation", "J/ApJS/211/24"),
        ("roq", "J/ApJS/254/26"),
        ("kepler", "V/133/kic"),
        ("berger", "J/AJ/159/280"),
    ]:
        options = {
            "-source": table,
            "-c": "287.91791 +45.592869",
            "-c.rs": 180 if key in ["gaia_field", "kepler"] else 5,
            "-out.max": 5000,
        }
        if key == "gaia_field":
            options.update(
                {
                    "-out": "Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Plx,Gmag,BPmag,RPmag,VarFlag,RUWE",
                    "Gmag": "<20",
                }
            )
        yield (
            key,
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode(options),
        )


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(fetch, catalogs()))
