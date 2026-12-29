"""Recreate public FITS and tabular inputs used in the two-source audit."""

from series import *
import hashlib, sys, requests
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlencode


def make(url, **kw):
    return url + "?" + urlencode(kw)


def records():
    dest = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/"
    q = "select top 10000 obs_collection,obs_id,instrument_name,access_url,em_min,em_max,t_min,s_resolution,t_exptime from ivoa.obscore where obs_collection <> 'TESS' AND INTERSECTS(s_region,CIRCLE('ICRS',290.217616834,37.857683969,0.00015))=1"
    g = "SELECT s.source_id,s.ra,s.dec,s.pmra,s.pmdec,s.phot_g_mean_mag,s.bp_rp,s.parallax,s.ruwe,s.phot_variable_flag,v.best_class_name FROM gaiadr3.gaia_source s LEFT JOIN gaiadr3.vari_classifier_result v ON v.source_id=s.source_id WHERE 1=CONTAINS(POINT('ICRS',s.ra,s.dec),CIRCLE('ICRS',290.22,37.77,0.25)) AND s.phot_g_mean_mag<21"
    src = {
        "nonTESS": make(
            dest + "argus/sync", REQUEST="doQuery", LANG="ADQL", QUERY=q, FORMAT="csv"
        ),
        "6791gaia": make(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            QUERY=g,
            MAXREC=100000,
        ),
        "iris2569880.fits": "https://mast.stsci.edu/api/v0.1/Download/file/?&uri=mast:HLSP/iris/002500000/002569880/hlsp_iris_kepler_kepler_kplr002569880-stitched_kepler_v1.0_lc.fits",
        "oid727201200026944": make(
            "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
            ID="727201200026944",
            FORMAT="csv",
        ),
    }
    for f in ("jcau96c6q", "jcau96cbq", "jexu15urq", "jexu15unq"):
        src[f + ".fits"] = make(
            "https://mast.stsci.edu/api/v0.1/Download/file",
            uri=f"mast:HST/product/{f}_flc.fits",
        )
    for f in pd.read_csv("exposures.csv").id:
        src[f + ".fits"] = make(
            dest + "caom2ops/sync",
            ID=f"cadc:CFHT/{f}.fits.fz",
            CIRCLE=f"{ra} {dec} 0.012",
        )
    return src


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def pixels(p):
    return hashlib.sha256(fits.getdata(p).astype(">f4").tobytes()).hexdigest()


def freeze():
    # Only the original study writes the release manifest.
    t = table()
    plan = t[
        (t.instrument_name == "MegaPrime")
        | ((t.instrument_name == "CFH12K MOSAIC") & (t.s_resolution < 2.15))
    ]
    t = plan[["id", "t_min", "instrument_name"]].copy()
    for name in ["sha256", "pixel_sha256"]:
        t[name] = [
            (
                ""
                if not (p := cache / (f + ".fits")).exists()
                else (digest if name == "sha256" else pixels)(p)
            )
            for f in t.id
        ]
    t.sort_values("id").to_csv("exposures.csv", index=False)
    other = [
        [k, digest(cache / k), url]
        for k, url in records().items()
        if not k.endswith("p.fits")
    ]
    pd.DataFrame(other, columns=["file", "sha256", "url"]).to_csv(
        "inputs.csv", index=False
    )


def download():
    cache.mkdir(exist_ok=True, parents=True)
    A = pd.read_csv("exposures.csv").dropna()
    exp = dict(zip(A.id + ".fits", A.sha256))
    pix = dict(zip(A.id + ".fits", A.pixel_sha256))
    exp.update(pd.read_csv("inputs.csv").set_index("file").sha256.to_dict())
    urls = records()

    def read(k):
        p = cache / k
        if not p.exists():
            resp = requests.get(urls[k], timeout=150)
            resp.raise_for_status()
            p.write_bytes(resp.content)
        if digest(p) != exp[k]:
            if k in pix and pixels(p) == pix[k]:
                print("Header changed, matching pixel array", k)
            else:
                raise ValueError(
                    "Inspect changed public product before proceeding: " + k
                )

    with ThreadPoolExecutor(3) as pool:
        list(pool.map(read, exp))
    print("Checked", len(exp), "archived inputs")


if __name__ == "__main__":
    download()
