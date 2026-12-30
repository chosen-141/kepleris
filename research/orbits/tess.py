import json
from xml.etree import ElementTree as ET

from collect import D, ThreadPoolExecutor, acquire, fetch, record


def files():
    u = {}
    for f in [D / "sectors", D / "sectors2"]:
        if not f.exists():
            continue
        tic = 48031665 if f.name == "sectors" else 272279981
        t = f"{tic:016d}"
        for z in json.loads(f.read_text())["results"]:
            name = f"{tic}-s{z['sector']}"
            u[name] = (
                f"https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=tess/public/tid/s{z['sector']}/{t[:4]}/{t[4:8]}/{t[8:12]}/{t[12:]}/"
            )
    return u


def curves(u):
    v = {}
    for k in u:
        if not (D / k).exists():
            continue
        for a in ET.parse(D / k).iter():
            if a.tag.endswith("Key") and a.text and a.text.endswith("s_lc.fits"):
                v[a.text.split("/")[-1]] = (
                    "https://stpubdata.s3.amazonaws.com/" + a.text
                )
    return v


if __name__ == "__main__":
    s = "https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=296.2320536&dec=47.6788626"
    fetch(("sectors2", s))
    u = files()
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(fetch, u.items()))
    v = curves(u)
    acquire(v)
    record({**u, "sectors2": s, **v}, "tess.csv")
