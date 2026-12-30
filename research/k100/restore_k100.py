"""Reacquire successful URLs alone. Preserve the recorded receipt even if a remote archive changed."""

import hashlib
import os
import sys
from pathlib import Path
import pandas as pd
from acquire import fetch
from tess import astrocut

root = Path(os.environ["K100"])
root.mkdir(exist_ok=True, parents=True)
bad = []
for n in "sources additional supplement beyond prf".split():
    for row in pd.read_csv(n + ".csv").itertuples():
        if row.sha256 == "failed":
            continue
        f = root / row.file
        if "--audit-only" not in sys.argv and not f.exists():
            if "/astrocut?" in row.url:
                astrocut(f, row.url)
            else:
                fetch((f, row.url))
        if not f.exists() or hashlib.sha256(f.read_bytes()).hexdigest() != row.sha256:
            bad.append(f.name)
if bad:
    raise SystemExit("Unavailable or changed products: " + ", ".join(bad))
print("Archive receipts match")
