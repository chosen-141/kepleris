"""Replay the analysis from the frozen input list or download those files first."""

import argparse
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests

from collect import ROOT, D, O
from inventory import check


def download(row):
    root = D if row.new else O
    root.mkdir(exist_ok=True, parents=True)
    dest = root / row.file
    if not dest.exists():
        r = requests.get(row.url, timeout=90)
        r.raise_for_status()
        dest.write_bytes(r.content)


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    manifest = pd.read_csv("manifest.csv")
    if args.fetch:
        gaia = pd.read_csv("sources.csv").query("file=='gaiadr3'").copy()
        gaia["new"] = True
        with ThreadPoolExecutor(max_workers=3) as pool:
            list(
                pool.map(
                    download,
                    pd.concat([manifest, gaia], ignore_index=True).itertuples(),
                )
            )
    check(manifest)
    if not (D / "gaiadr3").exists():
        raise FileNotFoundError("Missing Gaia DR3 cone search, rerun with --fetch")
    for name in [
        "profile_fit",
        "holdout",
        "independent",
        "years",
        "tests",
        "leakage",
        "columns",
        "locate",
        "shape",
        "plane",
        "crossfit",
        "timing",
        "figures",
    ]:
        print(name, flush=True)
        subprocess.run(
            [sys.executable, str(ROOT / (name + ".py"))],
            check=True,
            env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
        )


if __name__ == "__main__":
    run()
