"""Evaluate previously unused TESScut sectors of the ten intermediate-slope targets."""

import sys

sys.path[:0] = ["../depth", "../magellanic"]
from reduce_space import *


def jobs_new():
    old = pd.concat(
        [
            pd.read_csv("../depth/" + x + ".csv")
            for x in ["mast", "middle_log", "extra_log"]
        ]
    )
    targets = pd.read_csv("../depth/targets.csv")
    order = pd.read_csv("../depth/cadence.csv").name.to_list()
    jobs = []
    for n in order:
        r = next(targets[targets.name == n].itertuples(index=False))
        p, u = retrieve(r)
        if not p.exists():
            continue
        sectors = {int(x["sector"]): x for x in json.loads(p.read_text())["results"]}
        skip = set(old[old.name == n].sector)
        for s in sorted(set(sectors) - skip):
            jobs.append((r, s, sectors[s]["camera"], sectors[s]["ccd"]))
    return sorted(jobs, key=lambda j: j[1])


def worker(job):
    r, s, cam, ccd = job
    path, url = retrieve(r, s)
    row = [
        r.name,
        s,
        cam,
        ccd,
        url,
        hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "",
    ]
    try:
        out, arr = extract(r, s, path)
        with fits.open(path, memmap=False) as hd:
            med = np.nanmedian(hd[1].data["FLUX"])
        return [*row, "ok" if med > 1 and out[5] >= 0.1 else "scale", med, *out]
    except Exception as e:
        return [*row, type(e).__name__ + " " + str(e)[:80]] + [np.nan] * 12


if __name__ == "__main__":
    catalog()
    jobs2 = jobs_new()
    print(len(jobs2), flush=True)
    cols = "name sector camera ccd url hash status median n t x y response error aperture apError peakRadius peak dt".split()
    with ThreadPoolExecutor(3) as pool:
        import csv

        with open("additional.csv", "w") as f:
            w = csv.writer(f)
            w.writerow(cols)
            for i, j in enumerate(pool.map(worker, jobs2)):
                w.writerow(j)
                f.flush()
                if i % 20 == 0:
                    print(i, flush=True)
