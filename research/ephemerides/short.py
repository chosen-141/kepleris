"""Check both primary clocks against Kepler short cadence, held out of the survey."""

import collect as c
from targets import *
import re, concurrent.futures, io
from astropy.io import fits


def task(job):
    k, url = job
    try:
        data = c.read(url)
        a = c.sample.loc[k]
        with fits.open(io.BytesIO(data), memmap=False) as f:
            h = f[0].header
            assert h["KEPLERID"] == k
            d = f[1].data
            t = d["TIME"]
            p = d["PDCSAP_FLUX"]
            s = d["SAP_FLUX"]
            use = (d["SAP_QUALITY"] == 0) & np.isfinite(t + p + s) & (p > 0) & (s > 0)
            near = use & (
                abs((t - a.epoch + a.period / 2) % a.period - a.period / 2)
                < 2.2 * a.duration / 24
            )
            tag = "S" + str(h["QUARTER"]) + "m" + str(h["MONTH"])
            np.savez_compressed(W / f"{k}_{tag}.npz", t=t[near], p=p[near], s=s[near])
        return [
            k,
            url,
            len(data),
            hashlib.sha256(data).hexdigest(),
            tag,
            use.sum(),
            near.sum(),
        ]
    except Exception as e:
        print(k, e, flush=True)
        return [k, url, 0, "", type(e).__name__, 0, 0]


def main():
    c.sample = pd.read_csv("targets.csv", index_col="kic")
    c.cache = {}
    jobs = []
    source = pd.read_csv(
        "../dynamics/references.csv", index_col="file", drop=False
    ).loc["manifest.gz"]
    with c.gzip.open(verify(source), "rt") as f:
        for s in f:
            if not s.endswith("_slc.fits\n"):
                continue
            if "kplr011446443-" in s or "kplr010666592-" in s:
                k = int(s.split("kplr")[-1].split("-")[0])
                jobs.append((k, c.base + "kepler/public/" + s.strip()[2:]))
    print(len(jobs), flush=True)
    with concurrent.futures.ThreadPoolExecutor(3) as ex:
        rows = list(ex.map(task, jobs))
    d = pd.DataFrame(rows, columns="kic url size sha256 tag n retained".split())
    d.to_csv("short_files.csv", index=False)
    assert d[d["size"] > 0].duplicated(["kic", "tag"]).sum() == 0


if __name__ == "__main__":
    main()
