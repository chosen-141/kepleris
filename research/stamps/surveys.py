"""Public cone queries, Vega-style tabular VizieR and Gaia archive outputs cached as received."""

import requests, sys, time
from concurrent.futures import ThreadPoolExecutor
from download import root

cones = {"6791": (290.22, 37.77), "6819": (295.325, 40.187)}


def get(arg):
    name, source = arg
    ra, dec = cones[name]
    if source == "gaia":
        url = "https://gea.esac.esa.int/tap-server/tap/sync"
        query = f"""SELECT s.source_id,s.ra,s.dec,s.pmra,s.pmdec,s.phot_g_mean_mag,s.bp_rp,s.parallax,s.ruwe,s.phot_variable_flag,v.best_class_name FROM gaiadr3.gaia_source s LEFT JOIN gaiadr3.vari_classifier_result v ON v.source_id=s.source_id WHERE 1=CONTAINS(POINT('ICRS',s.ra,s.dec),CIRCLE('ICRS',{ra},{dec},0.25)) AND s.phot_g_mean_mag<21"""
        params = dict(
            REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query, MAXREC=100000
        )
    elif source == "simbad":
        url = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
        params = dict(
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            MAXREC=100000,
            QUERY=f"SELECT main_id,ra,dec,otype FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.25))",
        )
    else:
        url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
        params = {
            "-source": source,
            "-c": f"{ra} +{dec}",
            "-c.rm": 15,
            "-out.max": 50000,
            "-out.all": "",
        }
    path = root / (name + source.split("/")[-1])
    if path.exists():
        return
    for attempt in range(4):
        try:
            r = requests.get(url, params=params, timeout=150)
            print(r.url, r.status_code, len(r.content), r.text[:90], flush=True)
            r.raise_for_status()
            if b"ERROR" in r.content[:1000] or len(r.content) < 300:
                raise ValueError("response error")
            path.write_bytes(r.content)
            break
        except Exception as e:
            print(e, flush=True)
            time.sleep(5 * (attempt + 1))


if __name__ == "__main__":
    with ThreadPoolExecutor(3) as pool:
        list(
            pool.map(
                get,
                [
                    (c, s)
                    for s in (sys.argv[1:] or ["gaia", "B/vsx/vsx", "simbad"])
                    for c in cones
                ],
            )
        )
