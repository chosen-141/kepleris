"""Cone search for possible counterparts and blends around ranked Kepler positions."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
from urllib.parse import urlencode

from astropy.coordinates import SkyCoord
import numpy as np
import pandas as pd

from .catalog import cached

TAP = "https://gea.esac.esa.int/tap-server/tap/sync?"


def cone_query(stars: pd.DataFrame) -> str:
    filters = [f"1=CONTAINS(POINT('ICRS',s.ra,s.dec),CIRCLE('ICRS',{r.ra},{r.dec},0.003))"
               for r in stars.itertuples()]
    adql = ("SELECT s.source_id,s.ra,s.dec,s.phot_g_mean_mag,s.parallax,s.ruwe,"
            "s.phot_variable_flag,v.best_class_name FROM gaiadr3.gaia_source s "
            "LEFT JOIN gaiadr3.vari_classifier_result v ON s.source_id=v.source_id WHERE "
            + " OR ".join(filters))
    return TAP + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql))


def match(stars: pd.DataFrame, sources: pd.DataFrame) -> list[dict]:
    """Nearest within 2 arcsec, other variable sources through 10.8 arcsec, no PM correction."""
    rows = []
    sky = SkyCoord(sources.ra, sources.dec, unit="deg")
    for star in stars.itertuples():
        sep = sky.separation(SkyCoord(star.ra, star.dec, unit="deg")).arcsec
        order = np.argsort(sep)
        region = sources.assign(offset=sep).iloc[order[sep[order] <= 10.8]]
        out = {"kepid": star.kepid, "query": "ok", "n_sources": len(region)}
        if len(region) and region.iloc[0].offset <= 2:
            near = region.iloc[0]
            out.update(gaia=near.source_id, sep=near.offset, g=near.phot_g_mean_mag,
                       var=near.best_class_name, ruwe=near.ruwe)
            region = region.iloc[1:]
        blend = region[region.phot_variable_flag == "VARIABLE"].sort_values("phot_g_mean_mag")
        if len(blend):
            nb = blend.iloc[0]
            out.update(neighbor=nb.source_id, nsep=nb.offset, ng=nb.phot_g_mean_mag,
                       nvar=nb.best_class_name)
        rows.append(out)
    return rows


def query(cache, stars):
    url = cone_query(stars)
    path = cache / ("gaia_" + hashlib.sha256(url.encode()).hexdigest()[:16] + ".csv")
    try:
        raw = cached(url, path)
        sources = pd.read_csv(raw, dtype={"source_id": str})
        print(stars.index[0], len(sources), flush=True)
        return match(stars, sources)
    except (OSError, ValueError, AttributeError, KeyError) as error:
        print(stars.index[0], error, flush=True)
        return [{"kepid": k, "query": "failed"} for k in stars.kepid]


def run(cache, output):
    stars = pd.read_csv(output / "catalog_rank.csv")
    chunks = [stars.iloc[i:i+15] for i in range(0, len(stars), 15)]
    with ThreadPoolExecutor(2) as pool:
        results = [row for group in pool.map(lambda s: query(cache, s), chunks) for row in group]
    table = pd.DataFrame(results, columns=["kepid", "query", "n_sources", "gaia", "sep", "g",
                                          "var", "ruwe", "neighbor", "nsep", "ng", "nvar"])
    table.round(3).to_csv(output / "catalog_gaia.csv", index=False)
    print(table["query"].value_counts())
    print(table["var"].value_counts(dropna=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("research"))
    args = parser.parse_args()
    run(args.cache, args.output)
