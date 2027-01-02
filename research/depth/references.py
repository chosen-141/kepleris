import requests, time
from screen import *

terms = [
    '"transient eclipsing binaries"',
    '"eclipse depth variations" "OGLE"',
    '"eclipse depth" "Magellanic Clouds" triples',
    '"inclination changes" "OGLE" "Magellanic"',
    '"nodal precession" "OGLE" binaries',
    '"disappearing eclipses" "Magellanic"',
    '"eclipse depth changes" OGLE',
    '"OGLE-LMC-ECL-01166"',
    '"inclination" "eclipsing binaries" Magellanic Juryšek',
]
a = []
for i, q in enumerate(terms):
    f = C / f"refsDepth{i}.json"
    if not f.exists():
        time.sleep(0.75)
        x = requests.get(
            "https://api.openalex.org/works",
            params={
                "search": q,
                "per-page": 100,
                "select": "id,doi,title,publication_year",
            },
            timeout=20,
        )
        if x.ok:
            f.write_bytes(x.content)
        else:
            print(x.status_code)
            continue
    for x in json.loads(f.read_bytes())["results"]:
        a.append([q, *[x[k] for k in ["id", "title", "publication_year", "doi"]]])
d = pd.DataFrame(a, columns="query id title year doi".split()).drop_duplicates("id")
d.to_csv(C / "ref_depth.csv", index=False)
print(
    d[
        d.title.str.contains(
            "Magellanic|inclination chang|depth change|disappear|precessing|OGLE-",
            case=False,
            na=False,
        )
    ][["title", "year"]].to_string(index=False)
)
