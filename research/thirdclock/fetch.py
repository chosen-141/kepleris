"""Data receipts for the two KIC apertures and their Gaia counterpart."""

import hashlib
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
SRC = 2129761101110003200
BASE = "https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/"
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/355/epphot&Source=2129761101110003200&-out.all"
K = [11455484, 11455491]


def get(job):
    p, url = job
    if not p.exists():
        try:
            req = requests.get(url, timeout=25)
            req.raise_for_status()
            if p.suffix == ".fits":
                assert (
                    req.content.startswith(b"SIMPLE") and len(req.content) % 2880 == 0
                )
            p.write_bytes(req.content)
        except (AssertionError, requests.RequestException) as exc:
            print(p.name, str(exc)[:32], flush=True)
            return "failed"
    print(p.name, p.stat().st_size, flush=True)
    return hashlib.sha256(p.read_bytes()).hexdigest()


def collect(root):
    root.mkdir(parents=True, exist_ok=True)
    if (root / "manifest").exists():
        files = [
            Path(x).name for x in (root / "manifest").read_text().strip().splitlines()
        ]
        jobs = {file: BASE + f"{file[4:8]}/{file[4:13]}/{file}" for file in files}
        jobs["gaia"] = VIZ
        jobs["tce.csv"] = (
            "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?format=csv&query=select+*+from+q1_q17_dr25_tce"
        )
        jobs["eb"] = (
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FAJ%2F151%2F68&-out.max=5000"
        )
        for path, orig in [
            ("gaia", f"echoes/g{SRC}"),
            ("eb", "newplanets/variables"),
            ("tce.csv", "newplanets/tce.csv"),
        ]:
            if (root.parent / orig).exists() and not (root / path).exists():
                (root / path).write_bytes((root.parent / orig).read_bytes())
    else:
        old = pd.read_csv(HERE / "inputs.csv")
        old = old.loc[old.sha256 != "failed"].reset_index(drop=True)
        jobs = dict(zip(old.file, old.url))
    receipt = []
    for i in range(10 if "--watch" in sys.argv else 1):
        pending = [x for x in jobs if not (root / x).exists()]
        if pending:
            with ThreadPoolExecutor(3) as pool:
                early = pending[:1] + pending[-1:]
                if (
                    any(
                        x != "failed"
                        for x in pool.map(
                            get, [(root / k, jobs[k]) for k in dict.fromkeys(early)]
                        )
                    )
                    or i == 0
                ):
                    list(
                        pool.map(
                            get,
                            [(root / k, jobs[k]) for k in pending if k not in early],
                        )
                    )
        receipt = [
            [
                file,
                url,
                hashlib.sha256((root / file).read_bytes()).hexdigest()
                if (root / file).exists()
                else "failed",
            ]
            for file, url in jobs.items()
        ]
        D = pd.DataFrame(receipt, columns=["file", "url", "sha256"])
        if (root / "manifest").exists():
            D.to_csv(HERE / "inputs.csv", index=False)
        else:
            assert all(
                (old.sha256 == "failed")
                | (old.sha256 == D.sha256)
                | (~D.file.str.endswith(".fits"))
            )
        if not any(D.sha256 == "failed") or "--watch" not in sys.argv:
            break
        time.sleep(48)


if __name__ == "__main__":
    collect(Path(sys.argv[1]))
