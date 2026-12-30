from more import *
from acquire import plan
import gzip
from extra import H


def run():
    jobs = {}
    for k, names in plan(list(H)).items():
        for f in names:
            if f not in more:
                jobs[f] = url(f)
    with gzip.open(PRE / "manifest.gz", "rt") as a:
        for line in a:
            if "kplr006521045-" not in line:
                continue
            f = line.strip()[2:]
            if (
                f.endswith("_slc.fits") or f.endswith("_lpd-targ.fits.gz")
            ) and f not in paths.values():
                jobs[Path(f).name] = BASE + f
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(one, jobs.items()))
    pd.DataFrame(
        [
            [n, u, digest(CACHE / n) if (CACHE / n).exists() else "failed"]
            for n, u in jobs.items()
        ],
        columns=["file", "url", "sha256"],
    ).to_csv("supplement.csv", index=False)


if __name__ == "__main__":
    run()
