"""Shape, contamination, folded events, and catalog checks on the pulsator."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from calibration import fix_planet
from individual import DT, groups, mean_shape
from obtain import D
from photometry import spec
from pulsator import whiten


def vet():
    d = pd.read_csv("koi972_depths.csv")
    s = pd.read_csv("shapes.csv")
    s = s[s.method.eq("main")].set_index("koi")
    z = pd.read_csv(D / "tce.csv", low_memory=False).query("kepid==11013201")
    z[
        [
            "kepid",
            "tce_plnt_num",
            "tce_period",
            "tce_depth",
            "tce_duration",
            "tce_num_transits",
            "tce_max_mult_ev",
            "tce_dicco_mra",
            "tce_dicco_mra_err",
            "tce_dicco_mdec",
            "tce_dicco_mdec_err",
            "tce_dicco_msky",
            "tce_dicco_msky_err",
        ]
    ].to_csv("tce_context.csv", index=False)
    ps = pd.read_csv(D / "ps").query("hostname=='TOI-4588'").iloc[0]
    y = pd.read_csv(D / "toi").query("tid==48031665")
    audit = {
        "tic": ps.tic_id,
        "nea": ps.pl_name,
        "toi": y.toi.to_list(),
        "nea_period": ps.pl_orbper,
        "nea_epoch": ps.pl_tranmid - 2454833,
    }
    a = s.loc[972.01]
    audit["projected_drift_min"] = (
        (audit["nea_epoch"] - a.t_mid + a.period / 2) % a.period - a.period / 2
    ) * 1440
    out = []
    phase = []
    geom = []
    data = whiten()
    t, f, _m, _m1, _e, _q, _c, o, planets = data
    freq, amp = spec(t[o], f[o])
    top = pd.DataFrame({"frequency": freq, "ppm": amp})
    p, v = planets
    top["sampled_phase1"] = (freq * p.p + 0.5) % 1 - 0.5
    top["sampled_phase2"] = (freq * v.p + 0.5) % 1 - 0.5
    top["alias_days"] = p.p / abs(top.sampled_phase1)
    top["resolution_offset"] = (
        (abs(top.sampled_phase1) - abs((2 * p.p / v.p + 0.5) % 1 - 0.5))
        * np.ptp(t)
        / p.p
    )
    top.to_csv("pulsations.csv", index=False, float_format="%.9g")
    for i, u in enumerate(planets):
        x = d[d.koi == u.KOI]
        for label, mask in [
            ("all", x.npt.gt(0)),
            ("odd", x.epoch % 2 == 1),
            ("even", x.epoch % 2 == 0),
            ("early", x.t < 865),
            ("late", x.t >= 865),
            *[(f"season_{j}", x.quarter % 4 == j) for j in range(4)],
        ]:
            g = x[mask]
            out.append(
                {
                    "koi": u.KOI,
                    "cut": label,
                    "n": len(g),
                    "positive": sum(g.clean > 0),
                    "mean": g.clean.mean(),
                    "se": g.clean.sem(),
                    "raw": g.raw.mean(),
                    "pulse": g.pulse.mean(),
                    "raw_se": g.raw.sem(),
                }
            )
        a = s.loc[u.KOI]
        pos = fix_planet(u, a)
        h, j = pos.h, a.ingress
        # Conditional uniform disk estimates from 1.55 solar radii, 1.684 solar masses (Myers et al.).
        k0 = np.sqrt(a.depth * 1.0e-6)
        R = 1.55
        M = 1.684
        axis = (M * (pos.p / 365.25) ** 2) ** (1 / 3)
        tmax = 24 * pos.p / np.pi * np.arcsin(0.00465047 * R * (1 + k0) / axis)
        geom.append(
            {
                "koi": u.KOI,
                "k": k0,
                "r_earth": k0 * R * 109.076,
                "a_au": axis,
                "T14max": tmax,
                "T14_measured": a.duration_h,
                "FWHM_trapezoid": (1 - a.ingress) * a.duration_h,
            }
        )
        rows = groups(data, u)
        t0 = []
        curves = []
        for row in rows:
            dx = row["x"] - (pos.t0 + row["n"] * pos.p - row["t"])
            y = row["y"]
            b = abs(dx) > 0.7 * pos.h
            xx = np.column_stack((np.ones_like(dx), dx))
            zz = y - xx @ np.linalg.lstsq(xx[b], y[b], rcond=None)[0]
            t0.extend(dx * 24)
            curves.extend(np.column_stack([zz[:, 0], zz[:, 0] - zz[:, 1], zz[:, 1]]))
        r = pd.DataFrame(curves, columns=["raw", "clean", "pulse"])
        r["hours"] = np.array(t0)
        for j, b in r[(r.hours.abs() < 7)].groupby(np.floor(r.hours * 3)):
            phase.append(
                {
                    "koi": u.KOI,
                    "hours": b.hours.mean(),
                    "n": len(b),
                    "raw": b.raw.mean(),
                    "clean": b.clean.mean(),
                    "se": b.clean.sem(),
                    "pulse": b.pulse.mean(),
                    "model": -a.depth
                    * mean_shape(b.hours.mean() / 24, h, a.ingress, 0.26, DT),
                }
            )
    pd.DataFrame(out).to_csv("event_checks.csv", index=False, float_format="%.8g")
    pd.DataFrame(phase).to_csv("folds.csv", index=False, float_format="%.8g")
    pd.DataFrame(geom).to_csv("sizes.csv", index=False, float_format="%.7g")
    Path("identity.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(audit)
    print(pd.DataFrame(out).round(2).to_string(index=False))


if __name__ == "__main__":
    vet()
