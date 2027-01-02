"""Larger TESScut images as synchronous controls for the alias search."""

from extract import *
import requests, io, zipfile


def fetch(s, stream=False):
    u = pd.read_csv("tesslog.csv").set_index("sector").loc[s].url
    for size in [25, 25] if stream else [35, 35]:
        url = u.replace("x=7&y=7", f"x={size}&y={size}")
        try:
            r = requests.get(url, timeout=90)
            r.raise_for_status()
            with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                data = z.read(next(q for q in z.namelist() if q.endswith(".fits")))
            with fits.open(io.BytesIO(data), memmap=False) as hd:
                d = hd[1].data
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    x, y = WCS(hd[2].header).all_world2pix(77.4156667, -68.9081944, 0)
                t = d["TIME"].astype(float) + 7000 - 0.0008
                j = (d["QUALITY"] == 0) & np.isfinite(t)
                t, Y = t[j], d["FLUX"][j].astype("f4")
                i = np.flatnonzero(np.diff(np.floor(t * 24))) + 1
                M = np.array([np.nanmedian(block, axis=0) for block in np.split(Y, i)])
                T = np.array([np.median(block) for block in np.split(t, i)])
                if stream:
                    return dict(t=T, m=M, x=x, y=y), [
                        s,
                        url,
                        hashlib.sha256(data).hexdigest(),
                        len(t),
                        size,
                        x,
                        y,
                    ]
                np.savez_compressed(C / f"wide{s}.npz", t=T, m=M, x=x, y=y)
                print(s, M.shape, x, y, flush=True)
                return [s, url, hashlib.sha256(data).hexdigest(), len(t), size, x, y]
        except Exception as e:
            print(s, str(e)[:140], flush=True)
    raise ValueError(s)


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        rows = list(pool.map(fetch, [2, 39]))
    pd.DataFrame(rows, columns="sector url sha256 cadences size x y".split()).to_csv(
        "wide.csv", index=False
    )
