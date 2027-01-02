"""Look up the published object classification using SIMBAD and its source identifiers."""

from context import *

host = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"


def query(k):
    q = {
        "stellar": "SELECT main_id,sp_type,sp_bibcode,rvz_radvel,rvz_err,rvz_bibcode,plx_value,plx_err,pmra,pmdec FROM basic WHERE main_id='OGLE LMC-SC11 331582'",
        "magnitudes": "SELECT f.filter,f.flux,f.flux_err,f.bibcode FROM flux as f join basic as b on b.oid=f.oidref WHERE b.main_id='OGLE LMC-SC11 331582'",
        "spectra": "SELECT m.sptype,m.bibcode FROM mesSpT as m join basic as b on b.oid=m.oidref WHERE b.main_id='OGLE LMC-SC11 331582'",
    }[k]
    path = root / ("simbad_" + k)
    if not path.exists():
        r = requests.get(
            host,
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
            timeout=120,
        )
        print(k, r.status_code, r.text[:260], flush=True)
        if r.ok and "<" not in r.text[:52]:
            path.write_bytes(r.content)
    if path.exists():
        pd.read_csv(path).to_csv(k + ".csv", index=False)


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(3) as pool:
        list(pool.map(query, ["stellar", "magnitudes", "spectra"]))
