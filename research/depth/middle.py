"""Use additional, non-overlapping TESS sectors between the discovery endpoints."""

from reduce_space import *


def plan():
    z = pd.read_csv("space_check.csv")
    names = z[z.localized & ((z.signedZ >= 3) | (z.pairWins == 0))].name
    if "--extension" in sys.argv:
        names = ["OGLE-LMC-ECL-" + i for i in ["06409", "17863", "35747", "32605"]]
    work = []
    for r in targets():
        if r.name not in set(names):
            continue
        path, url = retrieve(r)
        seq = sorted(
            set(int(x["sector"]) for x in json.loads(path.read_bytes())["results"])
        )[3:-3]
        ix = np.linspace(0, len(seq) - 1, min(len(seq), 14)).round().astype(int)
        work.extend((r, seq[i]) for i in ix)
    return work


def run():
    prefix = "extra" if "--extension" in sys.argv else "middle"
    work = plan()
    print(len(work), flush=True)
    catalog()
    rows = []
    log = []

    def worker(job):
        r, s = job
        path, url = retrieve(r, s)
        try:
            out, arr = extract(r, s, path)
            rows.append([r.name, s, *out])
            status = "ok"
        except Exception as e:
            status = type(e).__name__ + " " + str(e)[:80]
        log.append(
            [
                r.name,
                s,
                url,
                hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "",
                status,
            ]
        )

    with ThreadPoolExecutor(3) as pool:
        for i, _ in enumerate(pool.map(worker, work)):
            if i % 10 == 0:
                print(i, len(rows), flush=True)
    pd.DataFrame(sorted(log), columns=pd.read_csv("mast.csv").columns).to_csv(
        prefix + "_log.csv", index=False
    )
    pd.DataFrame(sorted(rows), columns=pd.read_csv("space.csv").columns).to_csv(
        prefix + ".csv", index=False, float_format="%.8g"
    )


if __name__ == "__main__":
    run()
