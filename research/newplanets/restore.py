"""Restore precisely the published sample and verify all available checksums."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from acquire import BASE, HERE, fetch


def get(root, r, strict):
    sha = fetch((root / r.file, r.url))
    if sha != r.sha256:
        if sha == "failed" or strict or r.file.endswith(".fits"):
            raise ValueError(
                f"{r.file} failed or changed, received {sha}. Check your local copy and the upstream release."
            )
        print(f"Changed metadata {r.file} {sha}", flush=True)


def main(root, allow_drift):
    root.mkdir(exist_ok=True, parents=True)
    for name in ["catalogs", "references", "followup"]:
        data = pd.read_csv(HERE / f"{name}.csv")
        for r in data[data.sha256 != "failed"].itertuples():
            get(root, r, not allow_drift)
    products = pd.concat([pd.read_csv(HERE / f"products{j}.csv") for j in [0, 1]])
    products["url"] = [
        BASE + f"lightcurves/{name[4:8]}/{name[4:13]}/{name}" for name in products.file
    ]
    with ThreadPoolExecutor(3) as pool:
        for k, g in products.groupby(products.file.str[4:13].astype(int)):
            list(pool.map(lambda r: get(root, r, True), g.itertuples()))
            g[["file", "sha256"]].to_csv(root / f"{k}.receipt", index=False)
            print(k, len(g), flush=True)
    print("Verified", len(products), "long-cadence products.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument(
        "--allow-metadata-change",
        action="store_true",
        help="Warn on updated catalog listings. FITS integrity still enforced.",
    )
    args = parser.parse_args()
    main(args.cache, args.allow_metadata_change)
