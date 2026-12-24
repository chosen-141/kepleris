"""Match Kepler noise profiles to stellar peers and prioritize anomalous profiles.

Uses only DR25 features during scoring. Published binary labels enter after ranking.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import rankdata
from sklearn.covariance import LedoitWolf
from sklearn.decomposition import PCA
from sklearn.ensemble import IsolationForest
from sklearn.neighbors import LocalOutlierFactor

DURATIONS = np.array([1.5, 2, 2.5, 3, 3.5, 4.5, 5, 6, 7.5, 9, 10.5, 12, 12.5, 15])
CDPP = [f"rrmscdpp{int(d):02}p{int(d*10)%10}" for d in DURATIONS]
FIELDS = "kepid,tm_designation,ra,dec,teff,logg,kepmag,st_delivname,dutycycle,dataspan,nconfp,nkoi,ntce"
STELLAR = (
    "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+"
    + FIELDS + "," + ",".join(CDPP)
    + "+from+keplerstellar+where+st_delivname=%27q1_q17_dr25_stellar%27&format=csv"
)
EBS = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/151/68&-out.max=5000"


def cached(url: str, path: Path) -> Path:
    """Only rename finished downloads. Honor HTTP rate-limit errors."""
    if path.exists():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=180) as response, tmp.open("wb") as out:
                shutil.copyfileobj(response, out)
                size = response.headers.get("Content-Length")
                if tmp.stat().st_size == 0 or (size and int(size) != tmp.stat().st_size):
                    raise OSError("incomplete download")
            tmp.replace(path)
            return path
        except OSError as e:
            if getattr(e, "code", 500) < 500 or attempt == 2:
                raise
            time.sleep(2 ** (attempt + 1))
    raise RuntimeError("download failed")


def binary_ids(path: Path) -> set[int]:
    """Read only the main table. Later tables in this VizieR export use different keys."""
    raw = path.read_text().split("#Table", 2)[1].splitlines()
    if "151_68_catalog" not in raw[0]:
        raise ValueError("Expected Kirk et al. catalog")
    return {int(row.split("\t")[4]) for row in raw if row.strip() and
            not row.startswith("#") and len(row.split("\t")) > 4
            and row.split("\t")[4].strip().isdigit()}


def peer_residuals(table: pd.DataFrame, k: int = 48) -> tuple[np.ndarray, np.ndarray]:
    """Compare dispersion amplitude and shape to k matched stars excluding self."""
    if len(table) <= k:
        raise ValueError("Not enough comparison stars")
    coords = table[["kepmag", "teff", "logg", "dataspan", "dutycycle"]].to_numpy()
    coords = coords / [0.5, 500, 0.4, 300, 0.08]
    tree = cKDTree(coords)
    data = np.log10(table[CDPP].to_numpy())
    features = np.empty_like(data)
    radius = np.empty(len(data))
    for start in range(0, len(table), 2048):
        sl = slice(start, min(start + 2048, len(table)))
        dist, idx = tree.query(coords[sl], k=k + 1)
        # In the presence of exact duplicates, self need not be the first hit.
        idx[idx == np.arange(sl.start, sl.stop)[:, None]] = len(table)
        # Use distance order, preserving the nearest k even in exact ties.
        keep = np.argsort(idx == len(table), axis=1, kind="stable")[:, :k]
        neighbors = np.take_along_axis(idx, keep, axis=1)
        radius[sl] = np.take_along_axis(dist, keep, axis=1)[:, -1]
        features[sl] = data[sl] - np.median(data[neighbors], axis=1)
    return features, radius


def percentile(x: np.ndarray) -> np.ndarray:
    return rankdata(x) * 100 / len(x)


def rank(table: pd.DataFrame) -> pd.DataFrame:
    residual, radius = peer_residuals(table)
    amp = residual.mean(axis=1)
    # Remove amplitude before learning the dominant ways the duration profile bends.
    shape = residual - amp[:, None]
    pc = PCA(n_components=4, svd_solver="full").fit_transform(shape)
    x = np.column_stack((amp, pc))
    scale = np.maximum(np.quantile(x, .75, axis=0) - np.quantile(x, .25, axis=0), 1e-10)
    x = (x - np.median(x, axis=0)) / scale
    cov = LedoitWolf().fit(np.clip(x, -5, 5))
    distance = cov.mahalanobis(x)
    isolation = -IsolationForest(n_estimators=96, random_state=17, n_jobs=1).fit(x).score_samples(x)
    lof = -LocalOutlierFactor(n_neighbors=30, n_jobs=1).fit(x).negative_outlier_factor_
    score = (percentile(distance) + percentile(isolation) + percentile(lof)) / 3
    return table.assign(score=score, peer_ratio=10 ** amp, peer_radius=radius,
                        amp_only=amp, iforest=isolation, lof=lof, distance=distance).sort_values(
                            ["score", "kepid"], ascending=[False, True]).reset_index(drop=True)


def screen(cache: Path, output: Path) -> None:
    output.mkdir(exist_ok=True, parents=True)
    raw = cached(STELLAR, cache / "stellar")
    ebs = cached(EBS, cache / "check1")
    table = pd.read_csv(raw).sort_values("kepid")
    if not table.kepid.is_unique or not table.st_delivname.eq("q1_q17_dr25_stellar").all():
        raise ValueError("Unexpected stellar delivery or duplicate KICs")
    ids = binary_ids(ebs)
    if len(table) < 190000 or len(ids) < 2500:
        raise ValueError("Possible partial export")
    good = (table[CDPP] > 0).all(axis=1) & table.kepmag.between(8, 17.5)
    good &= (table.dataspan >= 500) & (table.dutycycle >= .5)
    good &= table.teff.between(3000, 9000) & table.logg.between(1.5, 5.2)
    good &= table[["ra", "dec"]].notna().all(axis=1)
    ranked = rank(table[good].reset_index(drop=True))
    ranked["eb_match"] = ranked.kepid.isin(ids)
    ranked.insert(0, "rank", np.arange(1, len(ranked) + 1))
    ranked.to_csv(cache / "ranked.csv", index=False)
    selected = ranked.head(500).copy()
    selected = selected.rename(columns={CDPP[0]: "cdpp_1p5h", CDPP[7]: "cdpp_6h", CDPP[-1]: "cdpp_15h"})
    cols = ("rank kepid ra dec kepmag teff logg cdpp_1p5h cdpp_6h cdpp_15h score nkoi ntce "
            "nconfp eb_match peer_ratio peer_radius tm_designation").split()
    selected[cols].round({"score": 5, "peer_ratio": 3, "peer_radius": 3}).to_csv(
        output / "catalog_rank.csv", index=False)
    stats = {
        "sources": [{"url": url, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
                    for url, path in [(STELLAR, raw), (EBS, ebs)]],
        "unique_kics": len(table), "eligible": len(ranked), "kirk_unique": len(ids),
        "eligible_eb": int(ranked.eb_match.sum()), "shortlist": len(selected),
        "with_tce": int((selected.ntce > 0).sum()), "with_koi": int((selected.nkoi > 0).sum()),
        "with_confirmed": int((selected.nconfp > 0).sum()),
        "kirk_matches_top_500": {key: int(ranked.nlargest(500, key).eb_match.sum())
                                 for key in [CDPP[7], "amp_only", "distance", "iforest", "lof", "score"]},
        "peer_radius_median": float(ranked.peer_radius.median()),
        "peer_radius_p99": float(ranked.peer_radius.quantile(.99)),
        "peer_radius_selected_median": float(selected.peer_radius.median()),
    }
    (output / "catalog_metrics.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("research"))
    args = parser.parse_args()
    screen(args.cache, args.output)
