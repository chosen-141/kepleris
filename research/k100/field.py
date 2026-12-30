"""Neighbour controls selected only by focal-plane geometry, brightness and availability."""

from get import *
from astropy.wcs import WCS
from astropy.io import fits
from acquire import url
import gzip


def select():
    with fits.open(CACHE / "pixels.fits.gz") as h:
        w = WCS(h[2].header, naxis=2)
    d = (
        pd.read_csv(
            PRE / "stellar", usecols=["kepid", "ra", "dec", "kepmag", "dutycycle"]
        )
        .drop_duplicates("kepid")
        .copy()
    )
    d = d[
        (d.kepid != 6521045)
        & (d.dutycycle > 0.65)
        & (abs(d.ra - 291.386) < 2)
        & (abs(d.dec - 41.99) < 1.6)
    ].copy()
    d["x"], d["y"] = w.all_world2pix(d.ra, d.dec, 0)
    d["dx"] = d.x - 4
    d["dy"] = d.y - 2
    d = d[(d.x > -230) & (d.x < 740) & (d.y > -585) & (d.y < 320)].copy()
    d["distance"] = np.hypot(d.dx, d.dy)
    d["file"] = d.kepid.map(lambda k: f"kplr{k:09d}-2010078095331_llc.fits")
    known = set(d.file)
    with gzip.open(PRE / "manifest.gz", "rt") as f:
        valid = set(
            line.strip().split("/")[-1]
            for line in f
            if "2010078095331_llc.fits" in line
        )
    d = d[d.file.isin(valid)]
    x = (
        pd.concat(
            [
                d.nsmallest(24, "distance"),
                d.loc[d.dx.abs().sort_values().index].head(18),
                d.loc[d.dy.abs().sort_values().index].head(18),
                d[d.kepmag < 11.85].nsmallest(20, "distance"),
            ]
        )
        .drop_duplicates("kepid")
        .copy()
    )
    return x


def run():
    x = select()
    print(x.shape, x.head(3))
    jobs = {}
    for r in x.itertuples():
        jobs[r.file] = url(r.file)
        if r.kepmag < 11.85 and r.kepmag > 9.6 or np.abs(r.dx) < 1:
            f = r.file.replace("_llc.fits", "_lpd-targ.fits.gz")
            jobs[f] = BASE + f"target_pixel_files/{f[4:8]}/{f[4:13]}/{f}"
    x.to_csv("neighbours_kic.csv", index=False, float_format="%.9g")

    def do(pair):
        f, u = pair
        if search(f).exists() and search(f) != CACHE / f:
            return
        return one(pair)

    with ThreadPoolExecutor(2) as pool:
        list(pool.map(do, jobs.items()))
    rows = []
    for n, u in jobs.items():
        path = search(n) if search(n).exists() else CACHE / n
        rows.append(
            [
                n,
                u,
                digest(path) if path.exists() else "failed",
                "new" if path == CACHE / n else "previous",
            ]
        )
    pd.DataFrame(rows, columns=["file", "url", "sha256", "origin"]).to_csv(
        "field.csv", index=False
    )


if __name__ == "__main__":
    run()
