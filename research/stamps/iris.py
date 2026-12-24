"""Fetch selected high-level products. Read URLs as data, never execute a download script."""

from literature import *
import concurrent.futures as cf, hashlib, time

manifest = "https://archive.stsci.edu/hlsps/iris/download_scripts/hlsp_iris_kepler_kepler_stitched_kepler_v1.0_download.sh"


def links():
    f = root / "iris.man"
    if not f.exists():
        r = requests.get(manifest, timeout=90)
        r.raise_for_status()
        f.write_bytes(r.content)
    return {
        int(re.search("kplr([0-9]+)-", u)[1]): u
        for u in re.findall(
            r'"(https://mast\.stsci\.edu/api/[^"]+\.fits)"', f.read_text()
        )
    }


def get(args):
    k, url = args
    f = root / f"iris{k}.fits"
    for attempt in range(4):
        try:
            if not f.exists():
                r = requests.get(url, timeout=90)
                r.raise_for_status()
                assert r.content.startswith(b"SIMPLE  =")
                f.write_bytes(r.content)
            with fits.open(f) as h:
                assert h[0].header["KEPLERID"] == k
                return [
                    k,
                    h[0].header["RA_OBJ"],
                    h[0].header["DEC_OBJ"],
                    len(h[1].data),
                    hashlib.sha256(f.read_bytes()).hexdigest(),
                ]
        except Exception as e:
            print(k, str(e)[:90], flush=True)
            time.sleep(4 * 2**attempt)
    return [k, None, None, 0, None]


if __name__ == "__main__":
    L = links()
    ids = [int(k) for k in paper().kic if k.isnumeric() and int(k) in L]
    print("requested", len(ids), flush=True)
    with cf.ThreadPoolExecutor(3) as pool:
        out = list(pool.map(get, [(i, L[i]) for i in ids]))
    pd.DataFrame(out, columns=["kic", "ra", "dec", "n", "sha256"]).to_csv(
        "iris_receipts.csv", index=False
    )
