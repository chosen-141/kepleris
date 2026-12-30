"""Estimate the column centroid of missing light, with roll-group control."""

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import ndtr

from profile_fit import D


def infer():
    e = pd.read_csv("column_events.csv")
    rows = []
    for tag in ["core", "all"]:
        data = e[e["mask"] == tag]
        for keep in ["all", "trim"]:
            Z = []
            for _, g in data.groupby(["koi", "season"]):
                for x in ["depth", "moment"]:
                    d = g[x] - g[x].median()
                    if keep == "trim":
                        g = g[abs(d) < 4.5 * 1.4826 * abs(d).median()]
                Z.append(g)
            d = pd.concat(Z)

            def axis(frame):
                return (
                    frame.groupby("q")[["depth", "moment"]]
                    .sum()
                    .reindex(np.arange(18), fill_value=0)
                    .to_numpy()
                )

            a = axis(d[d.koi < 972.015])
            b = axis(d[d.koi > 972.015])
            rng = np.random.default_rng(972)
            seasons = pd.read_csv("pixel_coverage.csv").season.to_numpy()
            draw = []
            for s in np.unique(seasons):
                ix = np.flatnonzero(seasons == s)
                draw.append(rng.choice(ix, size=(50000, len(ix)), replace=True))
            idx = np.column_stack(draw)
            for name, p in [("primary", a), ("candidate", b)]:
                depth, moment = p.sum(axis=0)
                estimate = moment / depth
                den, num = p[idx].sum(axis=1).T
                boot = num / den
                if name == "primary":
                    primary = boot
                    origin = estimate
                if name == "candidate":
                    delta = boot - primary
                rows.append(
                    [
                        tag,
                        keep,
                        name,
                        len(d[d.koi == (972.01 if name == "primary" else 972.02)]),
                        estimate,
                        np.std(boot),
                        *np.percentile(boot, [0.5, 2.5, 97.5, 99.5]),
                    ]
                )
            rows.append(
                [
                    tag,
                    keep,
                    "difference",
                    len(d),
                    estimate - origin,
                    np.std(delta),
                    *np.percentile(delta, [0.5, 2.5, 97.5, 99.5]),
                ]
            )
    out = pd.DataFrame(
        rows,
        columns=[
            "mask",
            "fit",
            "train",
            "n",
            "center",
            "sd",
            "q005",
            "q025",
            "q975",
            "q995",
        ],
    )
    out.to_csv("localization.csv", index=False, float_format="%.8g")
    print(out.to_string(), flush=True)


def response():
    gaia = pd.read_csv("neighbors.csv", dtype={"source_id": str})
    rows = []
    for f in sorted(D.glob("*lpd-targ.fits.gz")):
        with fits.open(f) as h:
            wcs = WCS(h[2].header)
            mask = h[2].data
            q = h[0].header["QUARTER"]
            x, y = wcs.all_world2pix(gaia.ra, gaia.dec, 0)
            for w in [0.5, 0.8, 1.1]:
                for tag, bit in [("core", 2), ("all", 1)]:
                    j, i = np.where((mask & bit) > 0)

                    def weight(x, w=w):
                        return ndtr((x + 0.5) / w) - ndtr((x - 0.5) / w)

                    P = weight(x[:, None] - i) * weight(y[:, None] - j)
                    cap = np.sum(P, axis=1)
                    center = (P @ i) / np.maximum(cap, 1.0e-20)
                    for z in range(1, len(x)):
                        rows.append(
                            [
                                gaia.source_id[z],
                                tag,
                                q,
                                w,
                                cap[z],
                                center[z] - center[0],
                                gaia.ratio_ppm[z] * cap[z] / cap[0],
                                x[z] - x[0],
                            ]
                        )
    r = pd.DataFrame(
        rows,
        columns=[
            "source_id",
            "mask",
            "q",
            "sigma",
            "capture",
            "displacement",
            "depth_ceiling",
            "ideal",
        ],
    )
    out = (
        r.groupby(["source_id", "mask", "sigma"])
        .agg(
            {
                "capture": "mean",
                "displacement": "mean",
                "depth_ceiling": "mean",
                "ideal": "mean",
            }
        )
        .reset_index()
    )
    out.to_csv("pixel_response.csv", index=False, float_format="%.7g")
    print(out[out.source_id == gaia.source_id[1]].to_string())


if __name__ == "__main__":
    infer()
    response()
