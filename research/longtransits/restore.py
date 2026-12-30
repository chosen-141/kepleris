"""Restore the frozen sample into LT. Check the checksums of every required file."""

import argparse
import time

import pandas as pd

from acquire import HERE, PRE, ROOT, digest, fetch, search, url


def check(path, u, expected, audit, drift=False):
    if not path.is_file() and not audit:
        if not fetch((path, u)):
            raise RuntimeError(
                f"Could not retrieve {path.name}. Retry later to resume."
            )
        time.sleep(0.25)
    if not path.is_file():
        raise FileNotFoundError(path)
    if digest(path) != expected:
        if not drift:
            raise ValueError(f"Checksum mismatch for {path.name}")
        print(f"Catalog changed {path.name}. This will be a new analysis.", flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--audit-only", action="store_true")
    p.add_argument(
        "--allow-drift",
        action="store_true",
        help="Accept changed metadata, while requiring exact FITS products.",
    )
    args = p.parse_args()
    tables = pd.read_csv(HERE / "sources.csv")
    for r in tables.itertuples():
        check(PRE / r.file, r.url, r.sha256, args.audit_only, args.allow_drift)
    release = pd.read_csv(HERE / "cohort.csv")
    files = pd.concat(pd.read_csv(f) for f in sorted(HERE.glob("files_*.csv")))
    for k, grp in files.groupby("kic"):
        for r in grp.itertuples():
            check(search(r.file), url(r.file), r.sha256, args.audit_only)
        if not args.audit_only:
            grp[["file", "sha256"]].to_csv(
                ROOT / f"{k}.receipt", index=False, header=False
            )
    if not args.audit_only:
        release.iloc[:, :15].to_csv(ROOT / "priority.csv", index=False)
    print(
        f"Checked {len(tables)} catalog/manifest files, {len(files)} light curves, {len(release)} systems."
    )


if __name__ == "__main__":
    main()
