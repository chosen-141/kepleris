"""Artifact controls selected before reading photometry, preserving the full MAST paths."""

from data import C, D, fetch, ThreadPoolExecutor
import json, numpy as np, pandas as pd, gzip, time, os, hashlib, sys

base = "https://stpubdata.s3.amazonaws.com/kepler/public/"
lists = {
    "stellar": json.loads((D.parent / "catalog_metrics.json").read_text())["sources"][
        0
    ]["url"],
    "manifest.gz": base + "manifest.txt.gz",
}


def select():
    for n, u in lists.items():
        original = os.getenv("P")
        if original and not (C / n).exists() and (C.parent / "newplanets" / n).exists():
            os.link(C.parent / "newplanets" / n, C / n)
        if not (C / n).exists():
            assert fetch((n, u))
    cols = [
        "kepid",
        "ra",
        "dec",
        "kepmag",
        "logg",
        "teff",
        "dataspan",
        "dutycycle",
        "rrmscdpp06p0",
        "nkoi",
        "ntce",
    ]
    field = pd.read_csv(C / "stellar", usecols=cols)
    a = field[field.kepid == 9146018].iloc[0]
    field["dist_arcmin"] = 60 * np.hypot(
        (field.ra - a.ra) * np.cos(np.radians(a.dec)), field.dec - a.dec
    )
    eligible = (
        field[
            (field.kepid != 9146018)
            & (field.dataspan > 1300)
            & (field.dutycycle > 0.70)
            & (field.rrmscdpp06p0 < 250)
        ]
        .sort_values("dist_arcmin")
        .copy()
    )
    near = eligible.head(32).copy()
    near["kind"] = "near"
    controls = eligible[
        (eligible.dist_arcmin < 50)
        & (~eligible.kepid.isin(near.kepid))
        & (eligible.ntce == 0)
        & (eligible.nkoi == 0)
    ].copy()
    controls["distance"] = np.sqrt(
        ((controls.kepmag - a.kepmag) / 0.4) ** 2
        + ((controls.teff - a.teff) / 400) ** 2
        + ((controls.logg - a.logg) / 0.35) ** 2
        + (np.log(controls.rrmscdpp06p0 / a.rrmscdpp06p0) / 0.2) ** 2
    )
    twins = controls.nsmallest(32, "distance").copy()
    twins["kind"] = "matched"
    stars = pd.concat([near, twins])
    stars.to_csv(D / "controls.csv", index=False, float_format="%.9g")
    files = []
    ids = set(stars.kepid)
    with gzip.open(C / "manifest.gz") as f:
        for line in f:
            if b"_llc.fits" not in line:
                continue
            value = line.decode().strip().removeprefix("./")
            name = value.split("/")[-1]
            if (
                name.startswith("kplr")
                and int(name[4:13]) in ids
                and "2009131105131" not in name
            ):
                files.append({"file": name, "url": base + value})
    return pd.DataFrame(files)


def retrieve(pair):
    n, u = pair
    if not (C / n).exists():
        time.sleep(0.4)
    return fetch(pair)


def run():
    global C
    (C / "nearby").mkdir(exist_ok=True)
    files = select()
    print(len(files), "archived products", flush=True)
    files.to_csv(C / "control_paths.csv", index=False)
    jobs = [("nearby/" + a.file, a.url) for a in files.itertuples()]
    with ThreadPoolExecutor(3) as pool:
        for iteration in range(3):
            missing = [j for j in jobs if not (C / j[0]).exists()]
            if not missing:
                break
            if iteration:
                time.sleep(50)
            for start in range(0, len(missing), 40):
                trial = list(pool.map(retrieve, missing[start : start + 40]))
                if not any(trial):
                    break


if __name__ == "__main__":
    run()
