"""Focused public aliases and bibliography search, preserving explicit access failures."""

import time
from urllib.parse import urlencode

import pandas as pd
import requests

from acquire import ROOT, digest

ids = {
    6521045: (291.3861294, 41.9901394, 159654016, "Kepler-100"),
    8874090: (287.0544674, 45.1803351, 158392088, "Kepler-834"),
}


def requests_for(k):
    ra, dec, tic, star = ids[k]
    yield "exofop", f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json"
    p = f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.021))"
    yield (
        "gaia",
        "https://gea.esac.esa.int/tap-server/tap/sync?"
        + urlencode(
            dict(
                REQUEST="doQuery",
                LANG="ADQL",
                FORMAT="csv",
                QUERY="SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,parallax,phot_variable_flag FROM gaiadr3.gaia_source WHERE "
                + p,
            )
        ),
    )
    yield (
        "simbad",
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync?"
        + urlencode(
            dict(
                REQUEST="doQuery",
                LANG="ADQL",
                FORMAT="csv",
                QUERY="SELECT main_id,otype,ra,dec FROM basic WHERE " + p,
            )
        ),
    )
    yield (
        "vsx",
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
        + urlencode(
            {"-source": "B/vsx/vsx", "-c": f"{ra} +{dec}", "-c.rs": 100, "-out.max": 50}
        ),
    )
    for n, q in enumerate(
        [
            f'"{star}" "single transit"',
            f'"{k}" transit',
            f'"{star}" planets radial velocity',
        ]
    ):
        yield (
            f"oa{n}",
            "https://api.openalex.org/works?"
            + urlencode(
                {"search": q, "per-page": 20, "select": "doi,title,publication_year"}
            ),
        )
    yield (
        "sectors",
        "https://mast.stsci.edu/tesscut/api/v0.1/sector?"
        + urlencode({"ra": ra, "dec": dec}),
    )


def run():
    table = []
    for k in ids:
        failures = 0
        for name, u in requests_for(k):
            f = ROOT / f"cat-{k}-{name}"
            code = "pending"
            if not f.exists() and failures < 4:
                try:
                    r = requests.get(u, timeout=40)
                    code = str(r.status_code)
                    if r.ok and b"<html" not in r.content[:180].lower():
                        f.write_bytes(r.content)
                    else:
                        failures += 1
                except Exception:
                    failures += 1
                    code = "error"
                time.sleep(2)
            if f.exists():
                code = "saved"
            print(k, name, code, flush=True)
            table.append([k, name, u, code, digest(f) if f.exists() else ""])
    pd.DataFrame(table, columns="kic service url status sha256".split()).to_csv(
        "external.csv", index=False
    )


if __name__ == "__main__":
    run()
