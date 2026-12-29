"""Retrieve public eclipse timings and comparison catalogs from VizieR."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests, pandas as pd, os, sys, hashlib, time

C = Path(os.environ.get("KEB_CACHE", "../../.cache/ebtiming"))
C.mkdir(exist_ok=True, parents=True)
base = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-out.max=unlimited&-source="
sources = {
    "c4": base + "J/AJ/147/45/table4",
    "b2": base + "J/MNRAS/455/4136/table2",
    "k1": base + "J/AJ/151/68/catalog",
    "cs": base + "J/AJ/147/45/binaries",
    "g1": base + "J/AJ/150/178/table1",
    "bb25": "https://arxiv.org/pdf/2502.09480",
}


def frame(k, **kwargs):
    return (
        pd.read_csv(C / k, sep="\t", comment="#", **kwargs)
        .iloc[2:]
        .reset_index(drop=True)
    )


def fetch(item):
    k, url = item
    if not (C / k).exists():
        for i in range(3):
            try:
                r = requests.get(url, timeout=100)
                r.raise_for_status()
                if "asu-tsv" in url and b"#Table" not in r.content:
                    raise ValueError(r.content[:120])
                (C / k).write_bytes(r.content)
                break
            except Exception as e:
                print(k, e, flush=True)
                time.sleep(1 + 2 * i)
    path = C / k
    if not path.exists():
        return
    print(k, len(path.read_bytes()), flush=True)
    return [k, hashlib.sha256(path.read_bytes()).hexdigest(), url]


def ranges():
    g = frame("cs")[["KIC", "Necl"]].astype(int).sort_values("KIC")
    print(len(g), g.Necl.sum())
    return {
        f"chunk{n:03}": base
        + "J/AJ/147/45/table1&KIC="
        + str(a.KIC.min())
        + ".."
        + str(a.KIC.max())
        for n, a in g.groupby(g.Necl.cumsum() // 200000)
    }


if __name__ == "__main__":
    with ThreadPoolExecutor(3) as pool:
        r = list(pool.map(fetch, sources.items()))
        tasks = ranges()
        print(len(tasks))
        if "test" in sys.argv:
            tasks = dict(list(tasks.items())[:2])
        r.extend(pool.map(fetch, tasks.items()))
    if any(x is None for x in r):
        raise RuntimeError("Retry incomplete archive responses before advancing")
    pd.DataFrame([x for x in r if x], columns=["name", "sha256", "url"]).to_csv(
        "receipts.csv", index=False
    )
