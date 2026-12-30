"""Kepler light curves and context for the anomalously negative timing score."""

import gzip
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from obtain import D, download, receipts, retrieve

base = "https://stpubdata.s3.amazonaws.com/kepler/public/"


def targets():
    if not (D / "manifest.gz").is_file():
        download(("manifest.gz", base + "manifest.txt.gz"))
    files = {}
    with gzip.open(D / "manifest.gz", "rt") as f:
        for line in f:
            if not ("011013201" in line or "011069176" in line):
                continue
            if not line.strip().endswith(("_llc.fits", "_slc.fits")):
                continue
            z = line.strip().removeprefix("./")
            if ("slc" not in line or "011013201" in line) and any(
                f"kplr{x:09d}-" in z for x in [11013201, 11069176]
            ):
                files[Path(z).name] = base + z
    return files


def context():
    u = {
        "manifest.gz": base + "manifest.txt.gz",
        "deck": "https://arxiv.org/pdf/1411.0004",
        "h17": "https://arxiv.org/pdf/1611.03516",
        "TESS": "https://arxiv.org/pdf/2207.08917",
        "Ofir25": "https://arxiv.org/pdf/2410.11401",
        "972": "https://iopscience.iop.org/article/10.3847/PSJ/abdb2e/pdf",
    }
    for q in u.items():
        download(q)
    receipts(u, "references.csv")


def ingest(files):
    rows = []
    for name, url in sorted(files.items()):
        if not (D / name).exists():
            continue
        with fits.open(D / name) as f:
            a = f[1].data
            keep = (a["SAP_QUALITY"] == 0) & np.isfinite(
                a["TIME"] + a["PDCSAP_FLUX"] + a["SAP_FLUX"]
            )
            rows.append(
                [
                    name,
                    f[0].header["KEPLERID"],
                    f[0].header["QUARTER"],
                    len(a),
                    int(keep.sum()),
                    url,
                    (D / name).stat().st_size,
                    hashlib.sha256((D / name).read_bytes()).hexdigest(),
                ]
            )
    pd.DataFrame(
        rows,
        columns=[
            "file",
            "kic",
            "quarter",
            "cadences",
            "retained",
            "url",
            "bytes",
            "sha256",
        ],
    ).to_csv("products.csv", index=False)


if __name__ == "__main__":
    context()
    files = targets()
    retrieve(files)
    ingest(files)
