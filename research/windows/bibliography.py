"""Query identifiers and linked bibliography of the known binary via SIMBAD TAP."""

from context import *


def main():
    host = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
    key = "b.main_id='OGLE LMC-SC11 331582'"
    qs = dict(
        identifiers="select i.id from basic as b join ident as i on i.oidref=b.oid where "
        + key,
        bibliography="select r.bibcode,r.title from basic as b join has_ref as h on h.oidref=b.oid join ref as r on r.oidbib=h.oidbibref where "
        + key,
    )

    def job(k):
        p = root / ("bib_" + k)
        if not p.exists():
            r = requests.get(
                host,
                params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=qs[k]),
                timeout=95,
            )
            print(k, r.status_code, r.text[:250], flush=True)
            if r.ok and not "<" in r.text[:55]:
                p.write_bytes(r.content)
        if p.exists():
            pd.read_csv(p).to_csv(k + ".csv", index=False)

    with cf.ThreadPoolExecutor(2) as pool:
        list(pool.map(job, qs))


if __name__ == "__main__":
    main()
