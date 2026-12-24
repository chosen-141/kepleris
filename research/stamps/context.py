"""Public cone context and exact reproducibility ledger for detector tiles."""

from localize import *
import hashlib, requests, json
from download import url, get
from concurrent.futures import ThreadPoolExecutor


def fetch_aux(initial=False):
    aux = json.loads(open("../catalog_metrics.json").read())["sources"]
    urls = {"stellar": aux[0]["url"], "check1": aux[1]["url"]}
    for key, query in [
        ("tce.csv", "*+from+q1_q17_dr25_tce"),
        ("koi.csv", "*+from+cumulative"),
        ("toi.csv", "toi,tid,ra,dec,pl_orbper+from+toi"),
    ]:
        urls[key] = (
            "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?format=csv&query=select+"
            + query
        )
    for name, link in urls.items():
        if not (root / name).exists():
            r = requests.get(link, timeout=200)
            r.raise_for_status()
            (root / name).write_bytes(r.content)
    if initial:
        return
    names = [
        "6791gaia",
        "6819gaia",
        "6791vsx",
        "6819vsx",
        "lit6791.pdf",
        "iris.man",
        "cones",
        "psf",
        "ps1",
        "warp",
    ]
    names += list(urls)
    A = pd.DataFrame(
        [
            [
                n,
                (root / n).stat().st_size,
                hashlib.sha256((root / n).read_bytes()).hexdigest(),
                urls.get(n, ""),
            ]
            for n in names
        ],
        columns=["file", "bytes", "sha256", "url_if_not_in_script"],
    )
    A.to_csv("context_sources.csv", index=False)


def receipt():
    rows = []
    for q in [1, 2, 3, 4, 13]:
        for p in sorted(root.glob(f"kplr*-{stamp[q]}.npz")):
            D = np.load(p)
            t = D["t"]
            i, _, ch = D["info"]
            src = root / (p.stem + "_lpd-targ.fits.gz")
            with src.open("rb") as fd:
                digest = hashlib.file_digest(fd, "sha256").hexdigest()
            rows.append(
                [
                    q,
                    i,
                    ch,
                    len(t),
                    D["med"].size,
                    t.min(),
                    t.max(),
                    src.stat().st_size,
                    digest,
                ]
            )
    pd.DataFrame(
        rows,
        columns=[
            "q",
            "tile",
            "channel",
            "ntime",
            "npix",
            "start",
            "end",
            "bytes",
            "sha256",
        ],
    ).to_csv("tiles.csv", float_format="%.8f", index=False)


def context():
    S = pd.read_csv("validation.csv").groupby("label").median().reset_index()
    S["ra"] = 290.22 + S.east / 3600 / np.cos(np.deg2rad(37.77))
    S["dec"] = 37.77 + S.north / 3600
    S = S[["label", "ra", "dec"]].copy()
    for name, cols in [
        ("tce", ["kepid", "tce_period"]),
        ("koi", ["kepoi_name", "koi_period"]),
        ("toi", ["toi", "tid", "pl_orbper"]),
    ]:
        A = pd.read_csv(root / (name + ".csv"), usecols=["ra", "dec", *cols]).dropna(
            subset=["ra", "dec"]
        )
        print(name, len(A))
        cross(S, A, "6791", name, cols)
    S.to_csv("planets.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    fetch_aux()
    context()
    receipt()
