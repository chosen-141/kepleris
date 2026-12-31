"""Check for later literature and the availability of additional TESS sectors."""

from targets import *
from urllib.parse import urlencode
from concurrent.futures import ThreadPoolExecutor
import json

jobs = {}
for key, phrase in [
    ("tres", "TrES-2b"),
    ("tresp", "TrES-2 b"),
    ("kep", "Kepler-1 b"),
    ("hat", "HAT-P-7b"),
]:
    jobs[key + "_crossref"] = "https://api.crossref.org/works?" + urlencode(
        {
            "query.bibliographic": phrase + " transit timing orbital decay",
            "filter": "from-pub-date:2024-01-01",
            "rows": 30,
            "select": "DOI,title,published",
        }
    )
    jobs[key + "_openalex"] = "https://api.openalex.org/works?" + urlencode(
        {
            "search": '"' + phrase + '" AND ("timing" OR "decay")',
            "filter": "from_publication_date:2024-01-01",
            "per-page": 50,
            "select": "doi,title,publication_date",
        }
    )
    jobs[key + "_arxiv"] = "https://export.arxiv.org/api/query?" + urlencode(
        {"search_query": 'all:"' + phrase + '"', "max_results": 40}
    )
for k in [10666592, 11446443]:
    r = pd.read_csv("targets.csv", index_col="kic").loc[k]
    jobs[str(k) + "_sectors"] = (
        "https://mast.stsci.edu/tesscut/api/v0.1/sector?"
        + urlencode({"ra": r.ra, "dec": r.dec})
    )


def look(item):
    key, url = item
    p = W / (key + ".search")
    try:
        if not p.exists():
            data = requests.get(url, timeout=25)
            data.raise_for_status()
            p.write_bytes(data.content)
        data = p.read_bytes()
        if key.endswith("arxiv"):
            import xml.etree.ElementTree as ET

            root = ET.parse(p)
            out = [
                (
                    key,
                    e.find("{*}id").text,
                    " ".join(e.find("{*}title").text.split()),
                    e.find("{*}published").text[:10],
                )
                for e in root.findall("{*}entry")
            ]
        elif key.endswith("sectors"):
            out = [
                (key, str(e["sector"]), "TESS sector", "")
                for e in json.loads(data)["results"]
            ]
        elif key.endswith("crossref"):
            out = [
                (
                    key,
                    e.get("DOI", ""),
                    " ".join(e.get("title", [])),
                    str(e.get("published", {}).get("date-parts", "")),
                )
                for e in json.loads(data)["message"]["items"]
            ]
        else:
            out = [
                (key, e["doi"], e["title"], e["publication_date"])
                for e in json.loads(data)["results"]
            ]
        return [key, url, len(out), hashlib.sha256(data).hexdigest()], out
    except Exception as e:
        return [key, url, str(e).split(" for url")[0][:95], ""], []


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as ex:
        rows = list(ex.map(look, jobs.items()))
    pd.DataFrame([q[0] for q in rows], columns="id url status sha256".split()).to_csv(
        "literature_queries.csv", index=False
    )
    pd.DataFrame(
        [x for q in rows for x in q[1]], columns="id ref title date".split()
    ).to_csv("literature_hits.csv", index=False)
