import time, urllib.parse, xml.etree.ElementTree as ET
from targets import *


def run():
    jobs = [
        'all:"TrES-2" AND (all:"decay" OR all:"TESS")',
        'all:"Kepler" AND all:"tidal decay" AND all:"TESS"',
        'all:"HAT-P-7" AND (all:"decay" OR all:"timing")',
        'all:"Kepler-17" AND (all:"decay" OR all:"timing")',
        'all:"orbital decay" AND all:"TESS" AND all:"hot Jupiters"',
    ]
    jobs += [
        'all:"HAT-P-7b" AND (all:"timing" OR all:"acceleration")',
        'all:"HAT-P-7" AND all:"light travel"',
        'all:"HAT-P-7" AND all:"TESS"',
        'all:"HAT-P-7" AND all:"Romer"',
        'all:"TrES-2b" AND (all:"decay" OR all:"tidal")',
        'all:"TrES-2" AND all:"timing"',
        'all:"TrES-2b" AND all:"TESS"',
    ]
    rows = []
    papers = []
    for j, job in enumerate(jobs):
        url = "https://export.arxiv.org/api/query?" + urllib.parse.urlencode(
            dict(search_query=job, max_results=40)
        )
        file = W / f"lit{j}.xml"
        if not file.exists():
            try:
                x = requests.get(url, timeout=20)
                x.raise_for_status()
                file.write_bytes(x.content)
            except Exception as e:
                rows.append([url, str(type(e)), ""])
                print(job, e, flush=True)
                continue
            time.sleep(3.1)
        d = ET.parse(file)
        for e in d.findall("{*}entry"):
            key = e.find("{*}id").text.split("/")[-1]
            title = " ".join(e.find("{*}title").text.split())
            papers.append([j, key, title, e.find("{*}published").text[:10]])
        rows.append(
            [
                url,
                len(d.findall("{*}entry")),
                hashlib.sha256(file.read_bytes()).hexdigest(),
            ]
        )
        print(j, len(papers), flush=True)
        pd.DataFrame(papers, columns=["query", "id", "title", "date"]).to_csv(
            "paper_hits.csv", index=False
        )
    pd.DataFrame(rows, columns=["url", "results", "sha256"]).to_csv(
        "queries.csv", index=False
    )


if __name__ == "__main__":
    run()
