"""A recent published sample for an independent sensitivity and period-window test."""

import time
from urllib.parse import urlencode

import pandas as pd

from acquire import PRE, ROOT, digest, fetch, plan, search, url

H = {
    12406749: [746.55, 1524.33],
    5113822: [453.14, 1464.13],
    4067925: [1250.11],
    5005121: [554.44],
}
hosts = {
    12406749: "Kepler-1752",
    5113822: "Kepler-199",
    4067925: "Kepler-1897",
    5005121: "Kepler-1811",
}


def meta():
    ps = pd.read_csv(PRE / "ps")
    rows = []
    for k, star in hosts.items():
        r = ps[ps.hostname == star].iloc[0]
        for suff, u in [
            (
                "sect",
                "https://mast.stsci.edu/tesscut/api/v0.1/sector?"
                + urlencode({"ra": r.ra, "dec": r.dec}),
            ),
            (
                "gaia",
                "https://gea.esac.esa.int/tap-server/tap/sync?"
                + urlencode(
                    dict(
                        REQUEST="doQuery",
                        LANG="ADQL",
                        FORMAT="csv",
                        QUERY=f"SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,parallax,phot_variable_flag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},0.021))",
                    )
                ),
            ),
        ]:
            f = ROOT / f"{k}.{suff}"
            if fetch((f, u)):
                rows.append([f.name, k, r.tic_id, u, digest(f)])
            time.sleep(0.7)
    pd.DataFrame(rows, columns=["file", "kic", "tic", "url", "sha256"]).to_csv(
        "extra_sources.csv", index=False
    )


def run():
    m = plan(list(H))
    for k, files in m.items():
        print(k, len(files))
        for f in files:
            if not fetch((search(f), url(f))):
                break
            time.sleep(0.35)
        else:
            (ROOT / f"{k}.receipt").write_text(
                "".join(f + "," + digest(search(f)) + "\n" for f in sorted(files))
            )


if __name__ == "__main__":
    meta()
    run()
