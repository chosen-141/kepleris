"""Export selected events with mission coordinates, measurements and status."""

import pandas as pd
from pathlib import Path
import json

R = Path(__file__).resolve().parent
stars = pd.read_csv(R.parent / "coolstars/cohort.csv").set_index("tic")


def get(k):
    return pd.read_csv(R / (k + ".csv"))


items = []


def add(tic, sector, time, excess, signal, notes):
    star = stars.loc[tic]
    out = dict(
        tic=int(tic),
        sector=int(sector),
        ra_tic=float(star.ra),
        dec_tic=float(star.dec),
        btjd=float(time),
        peak_fraction=float(excess),
        signal=signal,
        interpretation=notes,
    )
    items.append(out)


x = (
    get("crests")
    .query('cadence_s==20 and reduction=="pdc" and baseline=="local" and stage=="A"')
    .iloc[0]
)
add(
    206556679,
    104,
    x.peak_btjd,
    x.height,
    "Three broad crests",
    "Probable rotational modulation of a long flare-like complex. Priority unknown.",
)
for row in get("dilution").query("reference==60").itertuples():
    status = (
        "Flagged in previous two-minute screen"
        if row.previous
        else "Missed by previous two-minute screen"
    )
    add(
        row.tic,
        row.sector,
        row.btjd,
        row.fast_pdc,
        "Short burst",
        status + ". Source and priority unresolved.",
    )
pd.DataFrame(items).to_csv(R / "events.csv", index=False, float_format="%.12g")
(R / "events.json").write_text(json.dumps(items, indent=2) + "\n")
