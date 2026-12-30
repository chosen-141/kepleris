"""Targeted literature queries on single transits. Public OpenAlex works API."""

import json
import time
from urllib.parse import urlencode

import pandas as pd

from acquire import ROOT, digest, fetch

terms = [
    "long period transiting candidates Kepler single double Kawahara Masuda",
    "Kepler long period planet single transit Uehara",
    "Kepler planet candidates single double transit Osborn",
    "Long Period Transiting Planet Candidates Kepler Foreman Mackey",
    "duo transit Kepler long period candidates gas giants Herman",
    "Kepler single transits extrasolar planets Planet Hunters Wang",
    "Kepler long period single transit bridging TESS planetary systems",
    "single transits in Kepler multi planet systems companions",
]


def request(q):
    k, s = q
    u = "https://api.openalex.org/works?" + urlencode(
        {"search": s, "per-page": 12, "select": "title,doi,publication_year,locations"}
    )
    if fetch((ROOT / k, u)):
        try:
            z = json.loads((ROOT / k).read_text())
        except ValueError:
            return []
        return [
            [
                k,
                u,
                digest(ROOT / k),
                s,
                z["meta"]["count"],
                r.get("title"),
                r.get("doi"),
                "|".join(
                    str(x.get("pdf_url"))
                    for x in r.get("locations", [])
                    if "arxiv" in str(x.get("pdf_url"))
                ),
            ]
            for r in z["results"] or [{}]
        ]
    return []


def run():
    x = []
    for j, q in enumerate(terms):
        x.extend(request((f"lit{j}", q)))
        time.sleep(0.5)
    pd.DataFrame(
        x, columns="file url sha256 query count title doi papers".split()
    ).to_csv(ROOT / "lit.csv", index=False)
    pd.read_csv(ROOT / "lit.csv").to_csv("discovery.csv", index=False)


if __name__ == "__main__":
    run()
