"""Compare published variables, Gaia and HST sources in five Kepler blends."""

from pathlib import Path
import argparse
import hashlib
import io

import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree
from astropy.timeseries import LombScargle

ROOT = Path(__file__).parent
TARGETS = ["02", "06", "29", "39", "42"]


def get(cache):
    cache.mkdir(exist_ok=True, parents=True)
    for r in pd.read_csv(ROOT / "sources.csv").itertuples():
        path = cache / r.file
        if not path.exists():
            response = requests.get(r.url, timeout=90)
            response.raise_for_status()
            path.write_bytes(response.content)
        if hashlib.sha256(path.read_bytes()).hexdigest() != r.sha256:
            print("Check for changed service metadata or values in", r.file)


def viz(path):
    rows = [
        s for s in path.read_text().splitlines() if s.strip() and not s.startswith("#")
    ]
    if not rows:
        return pd.DataFrame()
    table = pd.read_csv(
        io.StringIO("\n".join(rows[:1] + rows[3:])), sep="\t", skipinitialspace=True
    )
    for key in table.select_dtypes(include=["object", "string"]).columns:
        table[key] = table[key].str.strip()
    return table


def sep(ra, dec, r, d):
    return 3600 * np.hypot((ra - r) * np.cos(np.deg2rad(d)), dec - d)


def xyz(ra, dec):
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])


def demarchi(cache, positions):
    dm = viz(cache / "suba")
    g = pd.read_csv(cache.resolve().parent / "6791gaia", dtype={"source_id": str})
    tree = cKDTree(xyz(g.ra, g.dec))
    dist, indices = tree.query(xyz(dm.RAJ2000, dm.DEJ2000), k=2)
    dist = np.rad2deg(2 * np.arcsin(dist / 2)) * 3600
    report = dm[["Name", "VType", "RAJ2000", "DEJ2000", "Period", "Memb"]].copy()
    for i in (0, 1):
        good = dist[:, i] < 3.0
        report["gaia" + str(i + 1)] = np.where(
            good, g.source_id.values[indices[:, i]], ""
        )
        report["sep" + str(i + 1)] = np.where(good, dist[:, i], np.nan)
    q = (
        positions[positions.label.str.startswith("6791")]
        .groupby("label")[["ra", "dec"]]
        .median()
    )
    dist, indices = cKDTree(xyz(q.ra, q.dec)).query(xyz(dm.RAJ2000, dm.DEJ2000))
    dist = np.rad2deg(2 * np.arcsin(dist / 2)) * 3600
    report["stamp"] = np.where(dist < 3, q.index.values[indices], "")
    report["stamp_arcsec"] = np.where(dist < 3, dist, np.nan)
    report.to_csv(ROOT / "demarchi.csv", index=False, float_format="%.6f")
    return dm


def hosts(cache, positions, dm):
    gaia = pd.read_csv(cache / "gaia", dtype={"source_id": str}).set_index("source_id")
    lit = pd.read_csv(ROOT.parent / "literature6791.csv", dtype=str).set_index("label")
    rows = []
    hst = []
    for suffix in TARGETS:
        label = "6791-" + suffix
        entry = lit.loc[label]
        q = positions[positions.label == label]
        ra, dec = q.ra.median(), q.dec.median()
        dd = sep(dm.RAJ2000, dm.DEJ2000, ra, dec)
        d = dm.loc[dd.idxmin()]
        prior = dict(
            prior=d.Name,
            prior_ra=d.RAJ2000,
            prior_dec=d.DEJ2000,
            prior_P=d.Period,
            prior_V=d.Vmag,
            prior_amp=d.Ampl,
            prior_member=d.Memb,
        )
        if suffix == "02":
            m = viz(cache / "harv").iloc[0]
            prior = dict(
                prior=m.ID,
                prior_ra=m.RAJ2000,
                prior_dec=m.DEJ2000,
                prior_P=m.Per,
                prior_V=m.Vmax,
                prior_amp=m.AV,
            )
        elif dd.min() > 3:
            prior = {}
        wt = viz(cache / ("hunt" + suffix))
        cg = viz(cache / ("cant" + suffix))
        for field in ("gaia_nearest", "paper_gaia"):
            if suffix == "42" and field == "gaia_nearest":
                continue
            sid = entry[field]
            g = gaia.loc[sid]
            row = dict(
                label=label,
                role=field,
                kic=entry.kic,
                gaia_dr3=sid,
                ra=g.ra,
                dec=g.dec,
                G=g.phot_g_mean_mag,
                parallax=g.parallax,
                e_parallax=g.parallax_error,
                PMRA=g.pmra,
                PMDE=g.pmdec,
                ruwe=g.ruwe,
                multi_peak=g.ipd_frac_multi_peak,
                Gscatter_proxy=np.sqrt(g.phot_g_n_obs) / g.phot_g_mean_flux_over_error,
                gaia_var=g.phot_variable_flag,
                stamp_ra=ra,
                stamp_dec=dec,
                stamp_arcsec=sep(g.ra, g.dec, ra, dec),
                P_stamp=2 / q.f.median(),
                nearest_dm_arcsec=dd.min(),
                **prior,
            )
            if prior:
                row["prior_arcsec"] = sep(
                    g.ra, g.dec, row["prior_ra"], row["prior_dec"]
                )
            if not wt.empty:
                for member in wt.itertuples():
                    if str(member.GaiaDR3) == sid:
                        row["hunt_prob"] = member.Prob
            if not cg.empty:
                for member in cg.itertuples():
                    if str(member.Source) == sid:
                        row["cantat_dr2_prob_same_id"] = member.Proba
            ps = pd.read_csv(cache / ("ps" + suffix), dtype={"objID": str})
            dp = sep(ps.raMean, ps.decMean, g.ra, g.dec)
            row["nearest_ps1"] = ps.objID.loc[dp.idxmin()]
            row["ps1_arcsec"] = dp.min()
            path = cache / ("hst" + suffix)
            if path.stat().st_size:
                h = pd.read_csv(path)
                dh = sep(h.MatchRA, h.MatchDec, g.ra, g.dec)
                h_id = h.MatchID.loc[dh.idxmin()]
                row["hsc"] = str(h_id)
                row["hsc_arcsec"] = dh.min()
                data = pd.read_csv(cache / ("hst_detail" + str(h_id)))
                for c in data.itertuples():
                    hst.append(
                        dict(
                            label=label,
                            role=field,
                            source=sid,
                            hsc=h_id,
                            ra=c.MatchRA,
                            dec=c.MatchDec,
                            product=c.ImageName,
                            band=c.Filter,
                            start_mjd=c.StartMJD,
                            end_mjd=c.StopMJD,
                            flux_aper2=c.FluxAper2,
                            mag_aper2=c.MagAper2,
                            mag_auto=c.MagAuto,
                            flags=c.Flags,
                        )
                    )
            rows.append(row)
    frame = pd.DataFrame(rows)
    frame.to_csv(ROOT / "hosts.csv", index=False, float_format="%.9f")
    pd.DataFrame(hst).to_csv(ROOT / "hst.csv", index=False, float_format="%.8f")
    print(
        frame[
            [
                "label",
                "role",
                "gaia_dr3",
                "stamp_arcsec",
                "prior",
                "prior_arcsec",
                "hsc_arcsec",
            ]
        ]
    )
    return pd.DataFrame(hst)


def gaia_period(cache):
    all_visits = viz(cache / "vizepoch")
    x = all_visits[(all_visits.GrVFlag == 0) & all_visits.Gmag.notna()].sort_values(
        "TimeG"
    )
    assert (x.Source == 2051291228279112448).all() and len(x) == 46
    t = x.TimeG.to_numpy() + 2455197.5 - 2454964.81810
    y = x.Gmag.to_numpy()
    f = 2 / 0.27182769
    ls = LombScargle(t, y)
    fr, power = ls.autopower(
        minimum_frequency=0.1, maximum_frequency=15, samples_per_peak=24
    )
    best = fr[np.argmax(power)]
    # Matched test for eclipse phase, positive in magnitudes.
    c = np.cos(2 * np.pi * t * f)
    s = np.sin(2 * np.pi * t * f)
    beta = np.linalg.lstsq(np.column_stack([np.ones_like(c), c, s]), y, rcond=None)[0]
    rows = []
    for sample, m in [
        ("all", np.ones(len(t), bool)),
        ("early", t < np.median(t)),
        ("late", t >= np.median(t)),
    ]:
        X = np.column_stack([np.ones_like(c), c, s])[m]
        fit = np.linalg.lstsq(X, y[m], rcond=None)[0]
        theory = c[m]
        actual = y[m]
        correlation = np.corrcoef(theory, actual)[0, 1]
        rows.append(
            dict(
                sample=sample,
                n=m.sum(),
                fixed_f=f,
                cos_mag=fit[1],
                sin_mag=fit[2],
                correlation=correlation,
                explained=1 - np.var(actual - X @ fit) / np.var(actual),
                blind_peak=best if sample == "all" else np.nan,
            )
        )
    # Fixed phase and period. Randomize phases in day blocks, preserving within-day order
    # and all time gaps inside each day. Circular phase randomization per observing day.
    days, idx = np.unique(np.floor(t), return_inverse=True)
    rng = np.random.default_rng(6791)
    null = rng.uniform(0, 2 * np.pi, (10000, len(days)))[:, idx]
    cc = np.cos(null + 2 * np.pi * t * f)
    null_corr = (cc @ (y - y.mean())) / (len(t) * y.std() * cc.std(axis=1))
    for name, frame in [
        ("all_finite", all_visits.dropna(subset=["Gmag", "TimeG"])),
        ("full_ccd", x[x.NG == 9]),
    ]:
        phase = (frame.TimeG.to_numpy() + 2455197.5 - 2454964.81810) * f
        rows[0]["r_" + name] = np.corrcoef(np.cos(2 * np.pi * phase), frame.Gmag)[0, 1]
    rows[0]["day_blocks"] = len(days)
    rows[0]["phase_randomized_ge_abs"] = int(
        (abs(null_corr) >= abs(rows[0]["correlation"])).sum()
    )
    print(pd.DataFrame(rows).to_string(index=False))
    pd.DataFrame(rows).to_csv(
        ROOT / "gaia_period.csv", index=False, float_format="%.9g"
    )
    pd.DataFrame(
        dict(
            time=x.TimeG.to_numpy(),
            G=y,
            phase=t / 0.27182769 % 1,
            model=beta[0] + beta[1] * c + beta[2] * s,
        )
    ).to_csv(ROOT / "gaia_fold.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache", type=Path)
    ap.add_argument("--fetch", action="store_true")
    a = ap.parse_args()
    if a.fetch:
        get(a.cache)
    positions = pd.read_csv(ROOT.parent / "positions.csv", dtype={"source_id": str})
    dm = demarchi(a.cache, positions)
    hosts(a.cache, positions, dm)
    gaia_period(a.cache)
