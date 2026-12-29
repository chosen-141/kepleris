"""Download only the 4 target light curves, 13 paired controls and TESS bandpass, verifying hashes."""

from pathlib import Path
import hashlib
import sys
import requests
import pandas as pd
from columns import R, Q, files


def URLs(n):
    sec, tic = n.split("-")[1:3]
    path = "/".join(tic[i : i + 4] for i in range(0, len(tic), 4))
    return [
        f"https://stpubdata.s3.amazonaws.com/tess/public/tid/{sec}/{path}/{n}",
        f"https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/{n}",
    ]


def prepare(p, sha, urls):
    if not p.exists():
        for u in urls:
            try:
                r = requests.get(u, timeout=90)
                r.raise_for_status()
                if hashlib.sha256(r.content).hexdigest() != sha:
                    raise ValueError("archive checksum changed")
                p.write_bytes(r.content)
                break
            except requests.RequestException as e:
                print(e)
    assert hashlib.sha256(p.read_bytes()).hexdigest() == sha, p


def run(base, fast, energy):
    for d in (base, fast, energy):
        d.mkdir(parents=True, exist_ok=True)
    C = R.parent / "coolstars"
    sha = (
        pd.concat([pd.read_csv(k / "receipts.csv") for k in [C, C / "extension", Q]])
        .set_index("filename")
        .sha256.to_dict()
    )
    stamps = [base / n for n in sha if n.endswith("_tp.fits")]
    paths = (
        [p for _, _, p in files(base, fast)]
        + stamps
        + [p.with_name(p.name.replace("_tp.fits", "_lc.fits")) for p in stamps]
    )
    for p in paths:
        prepare(p, sha[p.name], URLs(p.name))
    rec = (
        pd.read_csv(R.parent / "energy" / "calibrations.csv")
        .set_index("file")
        .loc["tess.txt"]
    )
    prepare(energy / "tess.txt", rec.sha256, [rec.url])
    print("Verified", len(paths), "FITS files and response curve.")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
