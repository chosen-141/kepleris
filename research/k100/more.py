from get import *
from acquire import url
from tess import astrocut
from urllib.parse import urlencode

more = {}
for k, ns in [
    (4067925, ["2009259160929", "2012179063303"]),
    (5005121, ["2012004120508", "2013131215648", "2010265121752"]),
    (5113822, ["2010174085026", "2013011073258"]),
]:
    for n in ns:
        f = f"kplr{k:09d}-{n}_llc.fits"
        more[f] = url(f)
for k, n in [
    (8874090, "2009259160929"),
    (6442340, "2010078095331"),
    (4067925, "2009259160929"),
]:
    f = f"kplr{k:09d}-{n}_lpd-targ.fits.gz"
    more[f] = BASE + f"target_pixel_files/{f[4:8]}/{f[4:13]}/{f}"
for k, n, ra, dec in [
    (5005121, 82, 289.9793241, 40.1427848),
    (4067925, 81, 294.2901043, 39.1268710),
]:
    more[f"{k}s{n}.fits"] = (
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut?"
        + urlencode(dict(ra=ra, dec=dec, sector=n, x=11, y=11, units="px"))
    )


def request(pair):
    f, u = pair
    if f.startswith("kplr"):
        return one(pair)
    return astrocut(CACHE / f, u)


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(request, more.items()))
    pd.DataFrame(
        [
            [n, u, digest(CACHE / n) if (CACHE / n).exists() else "failed"]
            for n, u in more.items()
        ],
        columns=["file", "url", "sha256"],
    ).to_csv("additional.csv", index=False)
