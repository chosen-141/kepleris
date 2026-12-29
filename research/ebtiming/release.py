"""Publish compact receipts and one Gaia NSS solution for offline fitting."""

import hashlib
import json
import pandas as pd
from gaia_orbit import sky, target, C
from nss import url

o = sky().loc[[target]].copy()
o = o[[x for x in o.columns if not o[x].isna().any()]]
o.to_csv("orbit.csv", index_label="kic")
if (C / "lit_receipts.csv").exists():
    df = pd.read_csv(C / "lit_receipts.csv")
    df = pd.concat([pd.read_csv("prior.csv").query('name=="vg11295026"'), df])
    df = pd.concat(
        [
            df,
            pd.DataFrame(
                [["dr3", hashlib.sha256((C / "dr3").read_bytes()).hexdigest(), url]],
                columns=df.columns,
            ),
        ]
    )
    df.to_csv("prior.csv", index=False)
    out = []
    for k in df.name:
        if k.startswith("oi_"):
            a = json.loads((C / k).read_text())
            out.append(
                dict(
                    id=k,
                    hits=a["meta"]["count"],
                    first_dois=" ".join(x["doi"] or "-" for x in a["results"][:6]),
                )
            )
    pd.DataFrame(out).to_csv("literature.csv", index=False)
