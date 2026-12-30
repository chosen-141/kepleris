"""High-time-resolution or pixel checks on noteworthy events."""

import time
from pathlib import Path

import pandas as pd

from acquire import BASE, ROOT, digest, fetch

files = [
    "lightcurves/0065/006521045/kplr006521045-2010049094358_slc.fits",
    "target_pixel_files/0065/006521045/kplr006521045-2010078095331_lpd-targ.fits.gz",
    "target_pixel_files/0088/008874090/kplr008874090-2009259160929_lpd-targ.fits.gz",
    "target_pixel_files/0040/004067925/kplr004067925-2009259160929_lpd-targ.fits.gz",
]


def run():
    for n in range(14):
        rows = []
        for f in files:
            x = ROOT / Path(f).name
            if not fetch((x, BASE + f)):
                break
            if f.endswith("gz"):
                assert x.read_bytes()[:2] == b"\x1f\x8b"
            rows.append([x.name, BASE + f, digest(x)])
        if len(rows):
            pd.DataFrame(rows, columns=["file", "url", "sha256"]).to_csv(
                "details.csv", index=False
            )
        if len(rows) == len(files):
            break
        time.sleep(min(130, 36 * (n + 1)))


if __name__ == "__main__":
    run()
