from screen import *
import requests, time


def scan(names):
    rows = []
    for n in names:
        f = C / ("prior_" + n + ".json")
        if not f.exists():
            time.sleep(0.65)
            try:
                x = requests.get(
                    "https://api.openalex.org/works",
                    params={
                        "search": '"' + n + '"',
                        "per-page": 20,
                        "select": "id,doi,title",
                    },
                    timeout=15,
                )
                if x.ok:
                    f.write_bytes(x.content)
                elif x.status_code == 429:
                    break
            except requests.RequestException:
                pass
        if f.exists():
            a = json.loads(f.read_bytes())
            for v in a["results"] or [{}]:
                rows.append(
                    [n, a["meta"]["count"], v.get("id"), v.get("title"), v.get("doi")]
                )
        else:
            rows.append([n, "error", "", "", ""])
    pd.DataFrame(rows, columns=["query", "count", "work", "title", "doi"]).to_csv(
        "prior.csv", index=False
    )


if __name__ == "__main__":
    d = pd.read_csv("targets.csv")
    scan(list(dict.fromkeys(list(d.name) + list(d.old.dropna()))))
