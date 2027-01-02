"""Reacquire anomalously low-noise images to check physical flux scales."""

from space import *


def check(job):
    r, s = job
    p, url = retrieve(r, s)
    if not p.exists():
        return
    with fits.open(p) as h:
        y = h[1].data["FLUX"]
        e = h[1].data["FLUX_ERR"]
        return [
            r.name,
            s,
            np.nanmedian(y),
            np.nanmedian(y[:, 3, 3]),
            np.nanmedian(e),
            np.nanstd(y),
            hashlib.sha256(p.read_bytes()).hexdigest(),
        ]


if __name__ == "__main__":
    d = pd.concat([pd.read_csv(x + ".csv") for x in ["space", "middle"]])
    work = []
    for r in targets():
        z = d[d.name == r.name]
        for s in set(z[z.error < 0.1].sector) | {
            z.sort_values("error").iloc[len(z) // 2].sector
        }:
            work.append((r, int(s)))
    with ThreadPoolExecutor(3) as pool:
        out = [x for x in pool.map(check, work) if x]
    pd.DataFrame(
        out, columns="name sector median center err std digest".split()
    ).to_csv("pixel_check.csv", index=False, float_format="%.6g")
