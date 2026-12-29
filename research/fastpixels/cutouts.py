"""Attempt independent TESSCut reductions from full-frame images."""

from pathlib import Path
import requests, hashlib, time, sys, io, zipfile


def run(cache):
    cache.mkdir(exist_ok=True, parents=True)
    urls = []
    for s in [104, 105]:
        u = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"
        q = dict(ra=19.34093, dec=-57.089168, y=9, x=9, units="px", sector=s)
        try:
            r = requests.get(u, params=q, timeout=120)
            print(s, r.status_code, len(r.content), r.content[:90], flush=True)
            if r.ok and zipfile.is_zipfile(io.BytesIO(r.content)):
                with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                    for f in z.namelist():
                        if not f.endswith(".fits"):
                            continue
                        dest = cache / Path(f).name
                        data = z.read(f)
                        dest.write_bytes(data)
                        urls.append(
                            f"{dest.name},{hashlib.sha256(data).hexdigest()},{r.url}"
                        )
        except Exception as ex:
            print(ex, flush=True)
        time.sleep(2)
    (cache / "cutouts.csv").write_text("file,sha256,url\n" + "\n".join(urls))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
