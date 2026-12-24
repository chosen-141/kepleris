"""Freeze a Q1 screen before consulting Q2/3 variability in the selected pixels."""

from localize import *
import json


def auxiliary():
    star = pd.read_csv(root / "stellar", usecols=["kepid", "ra", "dec", "nkoi", "ntce"])
    eb = pd.read_csv(root / "check1", sep="\t", comment="#", dtype=str).iloc[2:].copy()
    eb["ra"] = pd.to_numeric(eb._RA, errors="coerce")
    eb["dec"] = pd.to_numeric(eb._DE, errors="coerce")
    return star.dropna(subset=["ra", "dec"]), eb.dropna(subset=["ra", "dec"])


def select(field):
    s = pd.read_csv(root / (field + "sel1.csv"), dtype={"source_id": str})
    s["eligible"] = (
        (s.shape_error < 0.40)
        & (s.contrast >= 8)
        & (s.balance >= 0.55)
        & (s.phase_gap < 0.10)
        & (np.hypot(s.x - s.x0, s.y - s.y0) < 2.5)
        & (s.f >= 0.4)
    )
    S = s[s.eligible].copy()
    chosen = []
    for p in S.itertuples():
        if not any(np.hypot(p.x - r.x, p.y - r.y) < 2 for r in chosen):
            chosen.append(p)
    s["selected"] = s.index.isin([r.Index for r in chosen])
    S = s[s.selected].copy()
    star, eb = auxiliary()
    cross(S, star, field, "stellar", ["kepid", "nkoi", "ntce"])
    cross(S, eb, field, "eb", ["KIC", "Per"])
    if "source_id" in S:
        g = gaia(field)
        V = g[g.phot_variable_flag == "VARIABLE"].copy()
        cross(S, V, field, "var", [])
        d, _ = cKDTree(coords(g.ra, g.dec, field)).query(
            coords(S.ra, S.dec, field), k=2
        )
        S["second_g"] = d[:, 1]
    s.to_csv(root / (field + "audit.csv"), index=False)
    S.insert(0, "label", [f"{field}-{i + 1:02}" for i in range(len(S))])
    S.to_csv(root / (field + "freeze.csv"), index=False)
    return S


if __name__ == "__main__":
    for field in ["6791", "6819"]:
        S = select(field)
        print(field, len(S))
        print(
            S[(S.v_arcsec > 6) & (S.eb_arcsec > 10) & (S.stellar_arcsec > 3)][
                [
                    "label",
                    "ra",
                    "dec",
                    "f",
                    "amp",
                    "contrast",
                    "v_arcsec",
                    "stellar_arcsec",
                ]
            ]
            .round(4)
            .to_string(index=False)
        )
