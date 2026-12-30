"""When could TESS have sampled the published Kepler-1811.02 aliases?"""

import json
from urllib.parse import urlencode

import numpy as np
import pandas as pd
from astropy.io import fits

from acquire import PRE, ROOT, digest, fetch
from tess import astrocut


def run():
    f = ROOT / "5005121.sect"
    need = pd.read_csv("extra_sources.csv")
    src = need[need.file == f.name].iloc[0]
    assert fetch((f, src.url)) and digest(f) == src.sha256
    sectors = json.loads(f.read_text())["results"]
    ps = pd.read_csv("published.csv").query("kic==5005121")
    sources = []
    data = []
    for row in sectors:
        n = int(row["sector"])
        # An available exposure calendar in a neighboring Kepler field, without any target flux.
        f = PRE.parent / "confirm192" / f"cut{n:04d}.fits"
        u = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut?" + urlencode(
            dict(ra=287.91791, dec=45.592869, sector=n, x=13, y=13, units="px")
        )
        if not f.exists():
            f = ROOT / f.name
            if not astrocut(f, u):
                raise FileNotFoundError(f)
        d = fits.getdata(f, 1)
        t = d["TIME"].astype(float) + 2167
        v = np.sort(t[(d["QUALITY"] == 0) & np.isfinite(t)])
        step = np.median(np.diff(v))
        sources.append(
            [
                n,
                row["camera"],
                row["ccd"],
                v[0],
                v[-1],
                len(v),
                step * 1440,
                f.name,
                u,
                digest(f),
            ]
        )
        for p in ps.itertuples():
            for j in range(1, 12):
                center = 554.44 + j * p.period
                dt = 0.02 + j * p.radius_days
                h = 10.04 / 24
                if center + dt + h / 2 < v[0] or center - dt - h / 2 > v[-1]:
                    continue
                anchors = np.linspace(center - dt, center + dt, 201)
                counts = np.searchsorted(v, anchors + h / 2) - np.searchsorted(
                    v, anchors - h / 2
                )
                data.append(
                    [
                        n,
                        p.period,
                        p.radius_days,
                        j,
                        center - 2167,
                        dt,
                        int(counts[100]),
                        int(counts.min()),
                        int(counts.max()),
                        round(h / step),
                    ]
                )
    pd.DataFrame(
        sources,
        columns="sector target_camera target_ccd start_bk end_bk n cadence_min reference url sha256".split(),
    ).to_csv("sector_sources.csv", index=False, float_format="%.12g")
    pd.DataFrame(
        data,
        columns="sector period range_d cycle BTJD uncertainty nominal minimum maximum expected".split(),
    ).to_csv("sector_windows.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
