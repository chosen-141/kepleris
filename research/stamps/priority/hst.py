"""Assess F502N variability against nearby stars, with approximate mid-visit phases."""

import argparse
from pathlib import Path

from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy import constants as C
from astropy import units as u
import numpy as np
import pandas as pd
from audit import ROOT, xyz


def run(cache):
    hst = pd.read_csv(ROOT / "hst.csv")
    pairs = hst[(hst.label == "6791-02") & (hst.band == "F502N")].copy()
    # Use the geocentric barycentric correction at the interval midpoint.
    # HST orbit light time is <0.03 s. The time distribution of combined
    # exposures within the image interval matters much more.
    t = Time((pairs.start_mjd + pairs.end_mjd) / 2, scale="utc", format="mjd")
    direction = xyz([290.2612], [37.8135])[0]
    bary = (
        direction
        @ get_body_barycentric("earth", t).xyz.to_value(u.m)
        / C.c.value
        / 86400
    )
    bj = t.tdb.jd + bary
    pairs["mid_utc"] = t.isot
    pairs["mid_bjd_tdb"] = bj
    P = 0.279027932
    elapsed = (bj - 2454964.57880) / P
    pairs["phase_eclipse"] = elapsed % 1
    pairs["phase_err"] = np.hypot(0.00001, elapsed * 0.000000031) / P
    pairs["phase_halfspan"] = (pairs.end_mjd - pairs.start_mjd) / 2 / P
    Piris = 0.279027833962
    cycles = (bj - 2454833 - 850) / Piris
    pairs["iris_flux_phase"] = (2 * cycles - 0.0386154868) % 1
    pairs["iris_phase_period_only"] = 2 * abs(cycles) * 0.00000012881 / Piris
    pairs["pred_dim"] = np.cos(4 * np.pi * elapsed)
    pairs["iris_pred_dim"] = -np.cos(2 * np.pi * pairs.iris_flux_phase)
    pairs.to_csv(ROOT / "v522.csv", index=False, float_format="%.10f")
    all_field = pd.read_csv(cache / "field45")
    alts = []
    for match, rows in pairs.groupby("hsc"):
        images = rows["product"].tolist()
        for column in ["MagAper2", "MagAuto"]:
            good = all_field[
                (all_field.Flags == 0)
                & (all_field[column].between(14, 23))
                & (~all_field.MatchID.isin(pairs.hsc))
            ].copy()
            refs = good.pivot_table(
                index="MatchID", columns="ImageName", values=column
            )[images].dropna()
            offsets = refs.subtract(refs.mean(axis=1), axis=0).median(axis=0)
            controls = (refs - offsets).to_numpy()
            y = (
                rows["mag_aper2" if column == "MagAper2" else "mag_auto"].to_numpy()
                - offsets.to_numpy()
            )
            alts.append(
                dict(
                    match=match,
                    mag=column,
                    visits=len(y),
                    flagged=(rows["flags"] != 0).sum(),
                    refs=len(refs),
                    ref_med_range=np.median(np.ptp(controls, axis=1)),
                    ref_higher=(np.ptp(controls, axis=1) >= np.ptp(y)).sum(),
                    mag_range=np.ptp(y),
                    r_sanjayan=np.corrcoef(y, rows.pred_dim)[0, 1],
                    r_iris=np.corrcoef(y, rows.iris_pred_dim)[0, 1],
                )
            )
    frame = pd.DataFrame(alts)
    frame.to_csv(ROOT / "v522_check.csv", index=False, float_format="%.8g")
    print(
        pairs[
            [
                "hsc",
                "mid_utc",
                "phase_eclipse",
                "phase_err",
                "phase_halfspan",
                "mag_aper2",
                "pred_dim",
                "iris_pred_dim",
            ]
        ].to_string(index=False)
    )
    print(frame.to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache", type=Path)
    run(ap.parse_args().cache)
