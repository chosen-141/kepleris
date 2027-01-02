from extract import *


def fetch():
    r = SimpleNamespace(name=n, **catalog().loc[n].to_dict())
    path, url = retrieve(r, 64)
    print(
        "same bytes",
        hashlib.sha256(path.read_bytes()).hexdigest()
        == pd.read_csv("tesslog.csv").query("sector==64").sha256.item(),
    )
    with fits.open(path, memmap=False) as hd:
        d = hd[1].data
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            x, y = WCS(hd[2].header).all_world2pix(r.ra, r.dec, 0)
        ix, iy = np.meshgrid(np.arange(7) - x, np.arange(7) - y)
        t = d["TIME"].astype(float) + 7000 - 0.0008
        Y = d["FLUX"].reshape(len(t), -1).astype(float)
        j = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(Y).all(1)
        np.savez_compressed(
            C / "s64_fine.npz", t=t[j], Y=Y[j].astype("f4"), x=ix.ravel(), y=iy.ravel()
        )


if __name__ == "__main__":
    fetch()
