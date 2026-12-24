"""Count photometry by product hash. Run at repository root."""

from pathlib import Path
import json, runpy
import pandas as pd

R = Path("research")


def table(name):
    return pd.read_csv(R / name)


prior = runpy.run_path("research/full/ledger.py")["d"]
book = dict(zip(prior.digest, prior.target))


def append(key, label):
    if key in book:
        assert book[key] == label
    book[key] = label


for p in table("coolstars/extension/receipts.csv").itertuples():
    if p.filename.endswith("_lc.fits"):
        append(p.sha256, "TIC" + str(int(p.filename.split("-")[2])))
print("With cool stars", len(book), len(set(book.values())))
for a in table("kepler92/inputs.csv").itertuples():
    append(a.sha256, "KIC6196457" if a.group in ["SC", "LC"] else "TIC121943724")
print("With Kepler-92", len(book), len(set(book.values())))
for a in table("stamps/iris_receipts.csv").itertuples():
    append(a.sha256, "KIC" + str(a.kic))
print("With IRIS", len(book), len(set(book.values())))
A = table("stamps/priority/sources.csv")
append(A[A.file == "vizepoch"].sha256.iloc[0], "Gaia2051291228279112448")
T = set(book.values())
out = {
    "products": len(book),
    "catalog_labels": len(T),
    "by_prefix": {s: sum(k.startswith(s) for k in T) for s in ("Gaia", "KIC", "TIC")},
    "iris_rows": int(table("stamps/iris_spectra.csv").n.sum()),
}
print(out)
(R / "totals.json").write_text(json.dumps(out, indent=2) + "\n")
