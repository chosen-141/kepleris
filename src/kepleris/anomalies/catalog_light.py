"""Acquire and compare long-cadence Kepler observations of profile outliers."""
from __future__ import annotations

import argparse
import gzip
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import LombScargle

from .catalog import cached

BASE = "https://stpubdata.s3.amazonaws.com/kepler/public/"
# First available in each block. Later block uses a different camera season by default.
DATES = {2: "2009259160929", 3: "2009350155506", 1: "2009166043257", 5: "2010174085026",
         11: "2012004120508", 12: "2012088054726", 13: "2012179063303", 14: "2012277125453"}


def product(kic: int, q: int) -> str:
    code = f"{kic:09}"
    return f"lightcurves/{code[:4]}/{code}/kplr{code}-{DATES[q]}_llc.fits"


def select(cache: Path, stars: list[int]) -> list[tuple[int, int]]:
    manifest = cached(BASE + "manifest.txt.gz", cache / "manifest.gz")
    possible = {"./" + product(k, q): (k, q) for k in stars for q in DATES}
    with gzip.open(manifest, "rt") as fh:
        have = {possible[p] for line in fh if (p := line.strip()) in possible}
    pairs = []
    for k in stars:
        for block in [(2, 3, 1, 5), (11, 12, 13, 14)]:
            for q in block:
                if (k, q) in have:
                    pairs.append((k, q))
                    break
    return pairs


def load_curve(cache: Path, k: int, q: int):
    path = product(k, q)
    local = cached(BASE + path, cache / Path(path).name)
    with fits.open(local, memmap=False) as hdus:
        hdr, table = hdus[0].header, hdus[1].data
        if int(hdr["KEPLERID"]) != k or int(hdr["QUARTER"]) != q:
            raise ValueError("metadata mismatch")
        cols = ["TIME", "PDCSAP_FLUX", "SAP_FLUX", "SAP_BKG", "MOM_CENTR1", "MOM_CENTR2"]
        data = np.array([table[c] for c in cols], dtype=float)
        good = (table["SAP_QUALITY"] == 0) & np.isfinite(data[:3]).all(axis=0)
        return data[:, good], float(hdus[1].header.get("CROWDSAP", np.nan))


def download(cache, pairs, workers):
    def worker(pair):
        k, q = pair
        try:
            data, _ = load_curve(cache, k, q)
            return k, q, data.shape[1], "ok"
        except (OSError, KeyError, ValueError) as exc:
            return k, q, 0, str(exc)
    with ThreadPoolExecutor(workers) as pool:
        log = pd.DataFrame(pool.map(worker, pairs), columns=["kepid", "quarter", "good", "status"])
    log.to_csv(cache / "fetch.csv", index=False)
    print(log.status.value_counts(), flush=True)



def strength(t, y, f):
    """Standard LS power at a fixed frequency after removing a line."""
    valid = np.isfinite(t) & np.isfinite(y)
    if valid.sum() < 20:
        return np.nan
    x, values = t[valid], y[valid]
    centered = values - np.polyval(np.polyfit(x - x.mean(), values, 1), x - x.mean())
    if not np.std(centered):
        return np.nan
    return float(LombScargle(x, centered).power(f, method="cython"))


def analyze(data, crowd):
    t, pdc, sap, bkg, c1, c2 = data
    if len(t) < 500 or np.ptp(t) < 20 or np.median(pdc) <= 0 or np.median(sap) <= 0:
        raise ValueError("insufficient coverage or nonpositive median")
    y = pdc / np.median(pdc) - 1
    x = t - np.mean(t)
    residual = y - np.polyval(np.polyfit(x, y, 1), x)
    if not np.std(residual):
        raise ValueError("zero variance")
    ls = LombScargle(t, residual)
    frequency, power = ls.autopower(minimum_frequency=.1, maximum_frequency=24.,
                                    samples_per_peak=5, method="fast")
    # Refit the strongest Fourier peak directly on a local fine grid.
    peak = frequency[np.nanargmax(power)]
    grid = peak + np.linspace(-.15, .15, 15) / np.ptp(t)
    fine = ls.power(grid, method="cython")
    best = np.nanargmax(fine)
    f = grid[best]
    span = np.ptp(t)
    values = np.percentile(y, [.5, 99.5])
    return dict(good=len(t), start=t.min(), end=t.max(), span=span,
                range_pct=100*np.ptp(values), frequency=f, period=1/f,
                power=fine[best], sap=strength(t, sap, f), bkg=strength(t, bkg, f),
                c1=strength(t, c1, f), c2=strength(t, c2, f), crowd=crowd,
                min_time=t[y.argmin()], min_pct=y.min()*100,
                max_time=t[y.argmax()], max_pct=y.max()*100)


def summarize(cache: Path, output: Path):
    import json
    fetch = pd.read_csv(cache / "fetch.csv")
    records = []
    for row in fetch.itertuples():
        result = dict(kepid=row.kepid, q=row.quarter, status=row.status)
        if row.status == "ok":
            try:
                result.update(analyze(*load_curve(cache, row.kepid, row.quarter)))
            except (OSError, ValueError, np.linalg.LinAlgError) as exc:
                result["status"] = str(exc)
        records.append(result)
    detail = pd.DataFrame(records)
    detail.to_csv(cache / "details.csv", index=False)
    valid = detail[detail.status == "ok"]
    if valid.empty:
        raise RuntimeError("No usable light curves. Inspect fetch.csv and details.csv in the cache.")
    early = valid[valid.q < 10].set_index("kepid")
    late = valid[valid.q > 10].set_index("kepid")
    both = early.join(late, how="outer", lsuffix="_a", rsuffix="_b")
    both["repeat"] = (both.frequency_a - both.frequency_b).abs() <= 1 / both[["span_a","span_b"]].min(axis=1)
    both["strong"] = both.repeat & (both.power_a >= .15) & (both.power_b >= .15)
    both["sap_ok"] = (both.sap_a >= .10) & (both.sap_b >= .10)
    both["warning"] = (both[["c1_a", "c1_b", "c2_a", "c2_b", "bkg_a", "bkg_b"]].max(axis=1) >= .05
                         ) | (both[["crowd_a", "crowd_b"]].min(axis=1) < .8)
    both.to_csv(cache / "pairs.csv")
    cols = [f"{c}_{suffix}" for suffix in "ab" for c in ["q","period","power","range_pct"]]
    cols += ["repeat", "strong", "sap_ok", "warning"]
    for name in ("q_a", "q_b"):
        both[name] = both[name].astype("Int64")
    both[cols].round({"period_a": 7, "period_b": 7, "power_a": 3, "power_b": 3,
                      "range_pct_a": 3, "range_pct_b": 3}).to_csv(output / "catalog_lc.csv")
    stats = dict(manifest_matches=len(fetch), downloaded=int((fetch.status == "ok").sum()),
                 analyzed=len(valid), stars=len(both), cadences=int(valid.good.sum()),
                 paired=int(both.period_a.notna().mul(both.period_b.notna()).sum()),
                 repeat=int(both.repeat.sum()), strong=int(both.strong.sum()),
                 sap_supported=int((both.strong & both.sap_ok).sum()),
                 no_warning=int((both.strong & both.sap_ok & ~both.warning).sum()),
                 missing_pair_or_product=500-int((both.period_a.notna() & both.period_b.notna()).sum()),
                 failed=detail.loc[detail.status != "ok", ["kepid","q","status"]].to_dict("records"))
    print(stats, flush=True)
    (output / "catalog_lc_metrics.json").write_text(json.dumps(stats, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("research"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    stars = pd.read_csv(args.output / "catalog_rank.csv").kepid.tolist()
    pairs = select(args.cache, stars)
    print(f"{len(pairs)} products in manifest", flush=True)
    download(args.cache, pairs, args.workers)
    summarize(args.cache, args.output)
