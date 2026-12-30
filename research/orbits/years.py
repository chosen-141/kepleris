"""Cluster nearby TESS sectors by observing year as a conservative dependence check."""

import numpy as np
import pandas as pd

from independent import p_sign


def years():
    prod = pd.read_csv("manifest.csv").query("kic==11013201 and cadence=='TESS'")
    dates = dict(zip(prod.q, prod.file.str.slice(4, 8).astype(int)))
    ev = pd.read_csv("events.csv").query("koi==972.02 and cadence=='TESS'")
    combined = []
    details = []
    for name in ["main", "sap", "local1", "local2"]:
        if name in ["main", "sap"]:
            rows = ev[ev.method == name].copy()
            rows["sector"] = rows.group
            rows["h"] = rows.white_se**-2
            rows["g"] = rows.depth * rows.h
        else:
            rows = pd.read_csv("local_" + name[-1] + ".csv")
        rows["year"] = rows.sector.map(dates)
        grouped = rows.groupby("year").agg(
            g=("g", "sum"),
            h=("h", "sum"),
            events=("g", "count"),
            sectors=("sector", "nunique"),
        )
        g, h = grouped.g.values, grouped.h.values
        depth = g.sum() / h.sum()
        se = np.linalg.norm(g - depth * h) / h.sum() * np.sqrt(len(g) / (len(g) - 1))
        omit = (g.sum() - g) / (h.sum() - h)
        combined.append([name, len(g), depth, se, min(omit), max(omit), p_sign(g)])
        for i, r in enumerate(grouped.itertuples()):
            details.append([name, r.Index, r.events, r.sectors, r.g / r.h, omit[i]])
    pd.DataFrame(
        combined,
        columns=[
            "method",
            "years",
            "depth",
            "group_se",
            "omit_low",
            "omit_high",
            "p_sign",
        ],
    ).to_csv("years.csv", index=False, float_format="%.9g")
    pd.DataFrame(
        details, columns=["method", "year", "n", "sectors", "depth", "depth_without"]
    ).to_csv("annual.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    years()
