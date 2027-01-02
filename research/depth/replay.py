"""Verify numerical replay of measurements despite FITS byte differences."""

from reduce_space import *


def check(job):
    r, s = job
    p, url = retrieve(r, s)
    try:
        out, _ = extract(r, s, p)
        return [r.name, s, out[4], out[5], out[6], out[7]]
    except Exception:
        return None


if __name__ == "__main__":
    g = pd.read_csv("pixel_check.csv")
    look = {r.name: r for r in targets()}
    jobs = [(look[r.name], r.sector) for r in g.itertuples()]
    catalog()
    with ThreadPoolExecutor(3) as pool:
        z = pd.DataFrame(
            [x for x in pool.map(check, jobs) if x],
            columns="name sector response error aperture apError".split(),
        )
    d = pd.concat([pd.read_csv(x + ".csv") for x in ("space", "middle")])
    x = d.merge(z, on=["name", "sector"], suffixes=("", "_replayed"))
    x.to_csv("replay.csv", index=False, float_format="%.9g")
    print(len(x), abs(x.response - x.response_replayed).max())
