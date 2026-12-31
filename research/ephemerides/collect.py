"""Kepler and TESS archival timing survey. Read cutouts only in RAM."""

from targets import *
from astropy.io import fits
import io, gzip, csv, re, sys
from concurrent.futures import ThreadPoolExecutor

base = "https://stpubdata.s3.amazonaws.com/"


def read(url):
    p = cache.get(url.split("/")[-1])
    if p is not None:
        return p.read_bytes()
    x = requests.get(url, timeout=25)
    x.raise_for_status()
    return x.content


def task(pair):
    k, url = pair
    try:
        x = read(url)
        if "list-type=" in url:
            for key in re.findall("<Key>([^<]+-s_lc.fits)</Key>", x.decode()):
                yield from task((k, base + key))
            yield [k, url, len(x), hashlib.sha256(x).hexdigest(), "index", 0, 0]
            return
        with fits.open(io.BytesIO(x), memmap=False) as f:
            h = f[0].header
            d = f[1].data
            a = sample.loc[k]
            tess = "tess/" in url
            assert h["TICID"] == a.tic if tess else h["KEPLERID"] == k
            tag = "T" + str(h["SECTOR"]) if tess else "K" + str(h["QUARTER"])
            t = d["TIME"] + (2167 if tess else 0)
            v = d["PDCSAP_FLUX"].astype(float)
            y = d["SAP_FLUX"].astype(float)
            j = (
                (d["QUALITY" if tess else "SAP_QUALITY"] == 0)
                & np.isfinite(t + v + y)
                & (v > 0)
                & (y > 0)
            )
            keep = j & (
                abs((t - a.epoch + a.period / 2) % a.period - a.period / 2)
                < 2.2 * a.duration / 24
            )
            np.savez_compressed(
                W / f"{k}_{tag}.npz",
                t=t[keep],
                p=v[keep].astype("f4"),
                s=y[keep].astype("f4"),
            )
            yield [
                k,
                url,
                len(x),
                hashlib.sha256(x).hexdigest(),
                tag,
                j.sum(),
                keep.sum(),
            ]
    except Exception as e:
        yield [k, url, 0, "", type(e).__name__, 0, 0]


def go(job):
    return list(task(job))


if __name__ == "__main__":
    sample = pd.read_csv("targets.csv", index_col="kic")
    cache = {}
    if os.environ.get("LOCAL"):
        for name in Path(os.environ["LOCAL"]).rglob("*lc.fits"):
            cache[name.name] = name
    frozen = "--replay" in sys.argv
    if frozen:
        archive = read_parts("inventory")
        jobs = [
            (r.kic, r.url)
            for r in archive.itertuples()
            if r.url.endswith(".fits") and r.size
        ]
    else:

        def queries():
            for s in [
                81,
                80,
                82,
                75,
                74,
                14,
                15,
                26,
                40,
                41,
                53,
                54,
                55,
                96,
                97,
                98,
                107,
                108,
                109,
            ]:
                for k, a in sample.iterrows():
                    h = f"{a.tic:016d}"
                    yield (
                        k,
                        base
                        + f"?list-type=2&prefix=tess/public/tid/s{s:04d}/"
                        + "/".join(h[i : i + 4] for i in range(0, 16, 4))
                        + "/",
                    )

        dates = sorted(
            set(
                re.findall(
                    "kplr[0-9]+-([0-9]+)_llc.fits",
                    Path("../newworlds/files.csv").read_text(),
                )
            )
        )
        print("K quarters", len(dates), flush=True)
        kepler = [
            (
                k,
                base
                + "kepler/public/lightcurves/"
                + f"{k:09d}"[:4]
                + f"/{k:09d}/kplr{k:09d}-{date}_llc.fits",
            )
            for k in sample.index
            for date in dates
        ]
        from itertools import zip_longest

        jobs = [j for pair in zip_longest(queries(), kepler) for j in pair if j]
    out = W / "fetch.csv"
    with ThreadPoolExecutor(6) as pool, out.open("w") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow("kic url size sha256 tag n retained".split())
        for i, rows in enumerate(pool.map(go, jobs)):
            w.writerows(rows)
            fp.flush()
            if i % 50 == 0:
                print(i, len(jobs), flush=True)
    b = pd.read_csv(out)
    if frozen:
        assert set(
            archive.loc[
                archive.url.str.endswith(".fits") & (archive["size"] > 0), "sha256"
            ]
        ) == set(b.sha256)
    else:
        write_parts("inventory", b)
    print(b.tag.value_counts())
