"""Independent TESS pixels at LMC 08817, with no period or date cut on collection."""

from census import *

sys.path.insert(0, "../depth")
from space import retrieve, ThreadPoolExecutor, fits, WCS, hashlib, warnings, D
from types import SimpleNamespace

n = "OGLE-LMC-ECL-08817"


def job(pair):
    r, s = pair
    path, url = retrieve(r, s)
    if not path.exists():
        return [s, url, "", 0, 0, 0, "missing"]
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    with fits.open(path, memmap=False) as hd:
        d = hd[1].data
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            x, y = WCS(hd[2].header).all_world2pix(r.ra, r.dec, 0)
        ix, iy = np.meshgrid(np.arange(7) - x, np.arange(7) - y)
        R = np.hypot(ix, iy).ravel()
        t = d["TIME"].astype(float) + 7000 - 0.0008
        Y = d["FLUX"].reshape(len(t), -1).astype(float)
        j = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(Y).all(1)
        t, Y = t[j], Y[j]
        hdr = hd[0].header
        if len(t) < 300 or np.median(Y) < 1:
            return [s, url, digest, len(t), x, y, "reject"]
        # store numerically compact 1-hour pixel medians in a private cache
        g = np.floor(t * 24).astype(int)
        i = np.flatnonzero(np.diff(g)) + 1
        M = np.array(
            [np.median(block, axis=0) for block in np.split(np.column_stack((t, Y)), i)]
        )
        np.savez_compressed(C / f"w08817_{s}.npz", M=M.astype(float), R=R, x=x, y=y)
        return [s, url, digest, len(t), x, y, "ok"]


if __name__ == "__main__":
    r = SimpleNamespace(name=n, **catalog().loc[n].to_dict())
    f, url = retrieve(r)
    work = [
        (r, s)
        for s in sorted(
            set(int(x["sector"]) for x in json.loads(f.read_bytes())["results"])
        )
    ]
    with ThreadPoolExecutor(3) as pool:
        a = list(pool.map(job, work))
    pd.DataFrame(a, columns="sector url sha256 n x y status".split()).to_csv(
        "tesslog.csv", index=False
    )
