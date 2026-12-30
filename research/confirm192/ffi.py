"""TESS FFI cuts and high-level photometry request paths."""

from data import *
import json, zipfile
from io import BytesIO

tic = "0000000158626833"


def sectors():
    return [i["sector"] for i in json.loads((C / "sectors").read_text())["results"]]


def hlsp():
    for s in sectors():
        for name, v in [("tess-spoc", "v1"), ("qlp", "v01")]:
            f = f"hlsp_{name}_tess_ffi_s{s}-{tic}_tess_{v}_lc.fits"
            if name == "qlp":
                f = f"hlsp_qlp_tess_ffi_s{s}-{tic}_tess_v01_llc.fits"
            yield (
                f,
                "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/"
                + name
                + f"/s{s}/0000/0001/5862/6833/"
                + f,
            )


def cuturls():
    for s in sectors():
        yield (
            f"cut{s}.fits",
            "https://mast.stsci.edu/tesscut/api/v0.1/astrocut?"
            + urlencode(
                dict(ra=287.91791, dec=45.592869, sector=int(s), x=13, y=13, units="px")
            ),
        )


def download(it):
    name, url = it
    if (C / name).exists():
        return True
    try:
        r = requests.get(url, timeout=90)
        print(name, r.status_code, len(r.content), r.content[:49], flush=True)
        if r.ok and r.content.startswith(b"PK"):
            z = zipfile.ZipFile(BytesIO(r.content))
            files = [k for k in z.namelist() if k.endswith("fits")]
            assert len(files) == 1
            f = z.read(files[0])
            assert f.startswith(b"SIMPLE") and len(f) % 2880 == 0
            (C / name).write_bytes(f)
            return True
    except Exception as ex:
        print(name, str(ex)[:65])
    return False


def main():
    if "hlsp" in sys.argv:
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(fetch, hlsp()))
    else:
        for j in range(4):
            m = [it for it in cuturls() if not (C / it[0]).exists()]
            if not m:
                break
            with ThreadPoolExecutor(2) as pool:
                if any(list(pool.map(download, m[:2]))):
                    list(pool.map(download, m[2:]))
            if j < 3:
                time.sleep([25, 65, 130][j])


if __name__ == "__main__":
    main()
