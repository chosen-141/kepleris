"""Freeze, replay or verify only products used in this analysis."""

from data import *
from ffi import cuturls, download
from calibration import profiles, context
from field import catalogs
from neighbors import queries
from nearby import lists, base
import pandas as pd, numpy as np
from astropy.io import fits
from astropy.wcs import WCS

folder = D / "inputs"


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def science(p):
    if not p.name.startswith("cut"):
        return ""
    with fits.open(p) as h:
        value = hashlib.sha256()
        for key in ("TIME", "QUALITY", "FLUX"):
            arr = h[1].data[key].astype("<f8")
            arr[np.isnan(arr)] = np.nan
            value.update(arr.tobytes())
        xy = WCS(h[2].header).all_world2pix(287.91791, 45.592869, 0)
        value.update(np.round(np.array(xy), 7).astype("<f8").tobytes())
        return value.hexdigest()


def freeze():
    orig = {r["file"]: r["sha256"] for r in rows(D / "../newplanets/followup.csv")}
    ipix = {r["file"] for r in rows(D / "../k192/sources.csv") if r["use"] == "pixels"}
    entries = {}

    def add(n, url, kind, role):
        p = C / n
        assert p.exists(), n
        if n in entries:
            return
        entries[n] = dict(
            file=n,
            kind=kind,
            role=role,
            url=url,
            bytes=p.stat().st_size,
            sha256=digest(p),
            arrays=science(p),
        )

    for n, u in products():
        if n == "mast":
            continue
        if n == "sectors":
            kind, role = "TESSCut", "coverage"
        elif "_llc" in n:
            kind, role = "Kepler LC", "reused"
        elif n.endswith(".gz"):
            kind, role = "Kepler TPF", "reused" if n in ipix else "added"
        else:
            kind, role = (
                "TESS 2 min" if n.startswith("tess") else "Kepler SC",
                "added" if orig[n] == "failed" else "reused",
            )
        add(n, u, kind, role)
    for n, u in cuturls():
        role = (
            "overscan"
            if n in ["cut0026.fits", "cut0081.fits"]
            else ("overlap SPOC" if int(n[3:7]) in (74, 75, 80, 82) else "added")
        )
        add(n, u, "TESS FFI", role)
    for n, u in profiles():
        add(n, u, "Kepler PRF", "calibration")
    for n, u in list(context()) + list(catalogs()) + list(queries()):
        if n in ["gaia_field", "pair", "nasa"] or (
            n.startswith("paper") and (C / n).exists()
        ):
            add(n, u, "catalog", "context")
    for n, u in lists.items():
        add(n, u, "Kepler archive", "selection")
    folder.mkdir(exist_ok=True)
    table = pd.DataFrame(entries.values())
    table.to_csv(folder / "products.csv", index=False)
    print(table.groupby(["kind", "role"]).size())


def items():
    yield from rows(folder / "products.csv")
    yield from rows(folder / "crossmatches.csv")
    for path in sorted(folder.glob("control*.csv")):
        for r in rows(path):
            n = r["file"]
            kid = n[4:13]
            yield dict(
                file="nearby/" + n,
                url=base + f"lightcurves/{kid[:4]}/{kid}/{n}",
                sha256=r["sha256"],
            )


def restore(todo):
    (C / "nearby").mkdir(exist_ok=True)

    def pull(r):
        pair = (r["file"], r["url"])
        if pair[0].startswith("cut"):
            return download(pair)
        return fetch(pair)

    with ThreadPoolExecutor(3) as ex:
        for cycle in range(3):
            work = [r for r in todo if not (C / r["file"]).exists()]
            if not work:
                break
            if cycle:
                time.sleep(40)
            list(ex.map(pull, work))


def verify(todo):
    changed = []
    for r in todo:
        p = C / r["file"]
        if not p.exists():
            changed.append((p.name, "missing"))
        elif digest(p) != r["sha256"]:
            if r.get("arrays") and r["arrays"] == science(p):
                print(p.name, "regenerated, same science arrays")
            else:
                changed.append((p.name, "changed"))
    print(len(todo), "inputs.", len(changed), "changed or missing.", changed[:12])
    return changed


if __name__ == "__main__":
    if "freeze" in sys.argv:
        freeze()
    else:
        todo = list(items())
        if "restore" in sys.argv:
            restore(todo)
        fail = verify(todo)
        if "strict" in sys.argv and fail:
            raise SystemExit(1)
