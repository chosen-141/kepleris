"""Cross-check Gaia DR3 and Kepler eclipse clocks using only the measured coverage."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time

from fetch import HERE


def delta(t, p, e):
    return (t - e + p / 2) % p - p / 2


def model(t, m, component=1, phase_shift=0.0, cad=0.0):
    key = "geom_model_gaussian" + str(component) + "_"
    ph = m[key + "phase"] + phase_shift
    x = (np.arange(17) - 8) * cad / 17
    v = delta((t[..., None] + x - m.reference_time) * m.frequency, 1, ph)
    return np.exp(-0.5 * (v / m[key + "sigma"]) ** 2).mean(axis=-1)


def input_files(root):
    frames = [pd.read_csv(HERE / f"{name}.csv") for name in ("inputs", "other")]
    for r in pd.concat(frames).itertuples():
        if r.sha256 == "failed" or r.file.startswith("ref"):
            continue
        h = hashlib.sha256((root / r.file).read_bytes()).hexdigest()
        if h != r.sha256:
            if r.file.endswith(".fits"):
                raise ValueError("Different FITS")
            print("metadata changed", r.file)
    alerts = pd.read_csv(root / "tce.csv", low_memory=False)
    sel = alerts[alerts.kepid.isin([11455484, 11455491])].sort_values(
        ["kepid", "tce_plnt_num"]
    )
    subset = sel[
        [
            "kepid",
            "tce_plnt_num",
            "tce_time0bk",
            "tce_period",
            "tce_period_err",
            "tce_duration",
            "tce_depth",
            "tce_num_transits",
        ]
    ].copy()
    subset.to_csv(HERE / "tces.csv", index=False)
    print(subset.to_string(index=False))
    return subset, pd.read_csv(root / "model").iloc[0]


def gaia(root, T, m):
    g = (
        pd.read_csv(root / "gaia", comment="#", sep="\t", dtype=str)
        .iloc[2:]
        .apply(pd.to_numeric, errors="coerce")
    )
    good = g.GrVFlag.eq(0) & g.noisyFlag.eq(0) & np.isfinite(g.TimeG + g.Gmag)
    clean = g[good].copy().sort_values("TimeG")
    G = clean.TimeG.to_numpy()
    t = Time(2455197.5, G, format="jd", scale="tcb").tdb.jd - 2454833
    y = clean.Gmag.to_numpy()
    i = np.argmax(y)
    u1, u2 = T.iloc[:2].itertuples(index=False)
    p = u1.tce_period
    D1 = delta(t, p, u1.tce_time0bk) * 24
    D2 = delta(t, p, u2.tce_time0bk) * 24
    # Nominal Gaia DR3 prediction. The published width is a phase standard deviation.
    A = model(G, m, 1)
    B = model(G, m, 2)
    phi = delta((G - m.reference_time) * m.frequency, 1, m.geom_model_gaussian1_phase)
    pred = (
        m.geom_model_reference_level
        + A * m.geom_model_gaussian1_depth
        + B * m.geom_model_gaussian2_depth
    )
    rec = clean[
        [
            "TimeG",
            "Gmag",
            "FG",
            "e_FG",
            "NG",
            "RPmag",
            "FRP",
            "e_FRP",
            "BPmag",
            "BPrVFlag",
            "RPrVFlag",
        ]
    ].copy()
    rec["bkjd"] = t
    rec["primary_h"] = D1
    rec["secondary_h"] = D2
    rec["gaia_phase"] = phi
    rec["gaia_kernel"] = A
    rec["gaia_mag"] = pred
    rec.to_csv(HERE / "epochs.csv", index=False, float_format="%.12g")
    print(rec.loc[rec.gaia_phase.abs() < 0.04].to_string(index=False))
    bands = []
    for f in ["G", "RP"]:
        ok = (clean[f + "rVFlag"].values == 0) & np.isfinite(clean["F" + f].values)
        ok[i] = False
        r = clean["F" + f].values
        level = np.median(r[ok])
        loss = 1 - r[i] / level
        mad = np.median(abs(r[ok] - level)) * 1.4826
        bands.append(
            [
                f,
                ok.sum(),
                level,
                r[i],
                loss,
                clean["e_F" + f].values[i] / level,
                mad / level,
                (level - r[i]) / mad,
            ]
        )
    M = pd.DataFrame(
        bands,
        columns=[
            "band",
            "other_n",
            "baseline",
            "event",
            "loss",
            "formal_frac",
            "scatter_frac",
            "robust_deviation",
        ],
    )
    M.to_csv(HERE / "bands.csv", index=False, float_format="%.10g")
    print(M)
    # Primary only, no secondary weighting. Profiles are unweighted and conditional.
    phase = np.arange(50000) / 50000 * p
    cases = []
    for width in [0.18, 0.25, 0.35, 0.5]:
        w = u1.tce_duration * width
        V = np.exp(-0.5 * (delta(D1[None, :] / 24, p, phase[:, None]) * 24 / w) ** 2)
        for label, mask in [
            ("all", np.ones(len(y), bool)),
            ("remove_faintest", np.arange(len(y)) != i),
        ]:
            x = V[:, mask]
            z = y[mask] - y[mask].mean()
            # Center only the data. A dot product avoids division by near-zero template norms in gaps.
            score = x @ z
            cases.append(
                [label, width, score[0], np.sum(score >= score[0] - 1e-9), len(score)]
            )
    N = pd.DataFrame(
        cases,
        columns=["subset", "width_fraction", "score", "equal_or_better", "shifts"],
    )
    N.to_csv(HERE / "phase.csv", index=False, float_format="%.9g")
    print(N)
    alt = []
    for label, x in [
        ("Gaia", A),
        ("Kepler", np.exp(-0.5 * (D1 / (0.25 * u1.tce_duration)) ** 2)),
    ]:
        for remove in [False, True]:
            k = np.arange(len(y)) != i if remove else np.ones(len(y), bool)
            X = np.column_stack((np.ones(k.sum()), x[k]))
            yy = y[k]
            inv = np.linalg.pinv(X)
            fit = inv @ yy
            res = yy - X @ fit
            leverage = np.diag(X @ inv)
            scatter = np.std(res, ddof=2)
            alt.append(
                [
                    label,
                    remove,
                    k.sum(),
                    x[k].max(),
                    sum(x[k] > 0.1),
                    max(x[k] ** 2) / sum(x[k] ** 2),
                    leverage.max(),
                    fit[1],
                    np.linalg.norm(inv[1]) * scatter,
                    scatter,
                ]
            )
    U = pd.DataFrame(
        alt,
        columns=[
            "clock",
            "drop_faintest",
            "n",
            "peak",
            "n_over_tenth",
            "max_info",
            "max_leverage",
            "depth_mag",
            "se_mag",
            "rms_mag",
        ],
    )
    U.to_csv(HERE / "influence.csv", index=False, float_format="%.10g")
    print(U.to_string(index=False))
    summary = {
        "gaia_rows": len(g),
        "finite": int(g.Gmag.notna().sum()),
        "clean": len(clean),
        "gaia_days": 1 / m.frequency,
        "formal_depth_mag": m.geom_model_gaussian1_depth,
        "formal_se_mag": m.geom_model_gaussian1_depth_error,
        "gaia_sigma_phase": m.geom_model_gaussian1_sigma,
        "gaia_period_error_d": m.frequency_error / m.frequency**2,
        "event_time_g": G[i],
        "bkjd": t[i],
        "cycle": int(np.rint((t[i] - u1.tce_time0bk) / p)),
        "offset_min": D1[i] * 60,
        "coverage_primary": int(np.sum(abs(D1) < u1.tce_duration / 2)),
        "coverage_secondary": int(np.sum(abs(D2) < u2.tce_duration / 2)),
        "chance_halfwidth": u1.tce_duration / 24 / p,
        "chance_offset": abs(D1[i]) / 12 / p,
        "next_dt_h": (t[i + 1] - t[i]) * 24,
        "next_g": y[i + 1],
    }
    print(summary)
    return summary


def kepler(root, T, m):
    name = next(
        r.file
        for r in pd.read_csv(HERE / "inputs.csv").itertuples()
        if r.sha256 != "failed" and r.file.endswith(".fits")
    )
    with fits.open(root / name, memmap=False) as f:
        d = f[1].data
        assert f[0].header["KEPLERID"] == 11455491 and f[0].header["QUARTER"] == 17
        X = np.array(
            [d[col].astype(float) for col in ("TIME", "PDCSAP_FLUX", "SAP_FLUX")]
        )
        valid = (d["SAP_QUALITY"] == 0) & np.isfinite(X.sum(axis=0))
        t, y, a = X[:, valid]
    G = Time(2454833, t, format="jd", scale="tdb").tcb.jd - 2455197.5
    u, v = T.iloc[:2].itertuples(index=False)
    p = u.tce_period
    print("valid", len(t), "span", min(t), max(t))
    # Double-check primary and secondary eclipse depths on the faint Kepler echo.
    events = []
    for label, r in [("primary", u), ("secondary", v)]:
        e = r.tce_time0bk
        for n in np.unique(np.rint((t - e) / p).astype(int)):
            dx = t - e - n * p
            h = r.tce_duration / 24
            side = (abs(dx) > 0.68 * h) & (abs(dx) < 2.2 * h)
            core = abs(dx) < 0.5 * h
            if (
                min((side & (dx < 0)).sum(), (side & (dx > 0)).sum()) < 3
                or core.sum() < 5
            ):
                continue
            outputs = []
            for flux in [y, a]:
                X = np.vander(dx[side], 2)
                beta = np.linalg.lstsq(X, flux[side], rcond=None)[0]
                Z = np.vander(dx[core], 2)
                w = Z.mean(axis=0)
                depth = (Z @ beta - flux[core]).mean() / beta[-1] * 1e6
                noise = (
                    (flux[side] - X @ beta).std(ddof=2)
                    / beta[-1]
                    * 1e6
                    * np.sqrt(1 / core.sum() + w @ np.linalg.pinv(X.T @ X) @ w)
                )
                outputs.extend([depth, noise])
            events.append([label, n, e + n * p, core.sum(), *outputs])
    V = pd.DataFrame(
        events,
        columns=["type", "cycle", "bkjd", "n", "pdc", "error", "sap", "sap_error"],
    )
    V.to_csv(HERE / "events.csv", index=False, float_format="%.11g")
    print(V.to_string(index=False))
    # Remove both Kepler eclipse windows, then compare Gaia's rapid signal to other phases.
    mask = (abs(delta(t, p, u.tce_time0bk)) > u.tce_duration / 24) & (
        abs(delta(t, p, v.tce_time0bk)) > v.tce_duration / 24
    )
    tt = t[mask]
    gg = G[mask]
    rows = []
    plotted = []
    cadence = 0.02043365
    phi = (
        (gg - m.reference_time) * m.frequency - m.geom_model_gaussian1_phase + 0.5
    ) % 1 - 0.5
    for label, flux in [("pdc", y), ("sap", a)]:
        z = flux[mask]
        for width in [1.0, 1.5, 2.0]:
            med = (
                pd.Series(z, index=pd.to_timedelta(tt, unit="d"))
                .rolling(pd.Timedelta(days=width), center=True, min_periods=7)
                .median()
                .values
            )
            q = (1 - z / med) * 1e6
            use = np.isfinite(q)
            shifts = np.arange(512) / 512.0
            x = model(gg[use][None, :], m, 1, shifts[:, None, None], cadence)
            q = q[use] - q[use].mean()
            x -= x.mean(axis=1, keepdims=True)
            denom = (x**2).sum(axis=1)
            beta = (x @ q) / denom
            zscore = (x @ q) / np.sqrt(denom)
            # Reference distribution at the same period outside the nominal eclipse.
            placebos = abs(delta(shifts, 1, 0)) > 0.09
            rms = zscore[placebos].std() / np.sqrt(denom[0])
            nearby = abs(delta(shifts, 1, 0)) < 0.05
            rows.append(
                [
                    label,
                    width,
                    len(q),
                    beta[0],
                    rms,
                    zscore[0] / zscore[placebos].std(),
                    (zscore[placebos] >= zscore[0]).mean(),
                    beta[nearby].max(),
                    beta.max(),
                    beta.min(),
                ]
            )
            if width == 1.5 and label == "pdc":
                for b in range(-25, 25):
                    f = (phi[use] >= b / 50) & (phi[use] < (b + 1) / 50)
                    if f.sum():
                        plotted.append(
                            [
                                (b + 0.5) / 50,
                                f.sum(),
                                q[f].mean(),
                                q[f].std(ddof=1) / np.sqrt(f.sum()),
                            ]
                        )
    pd.DataFrame(plotted, columns=["phase", "n", "depth", "sem"]).to_csv(
        HERE / "fold.csv", index=False, float_format="%.8g"
    )
    F = pd.DataFrame(
        rows,
        columns=[
            "flux",
            "window",
            "n",
            "depth",
            "scatter",
            "scaled",
            "stronger",
            "near_max",
            "anywhere_max",
            "anywhere_min",
        ],
    )
    print(F.to_string(index=False))
    F.to_csv(HERE / "rapid.csv", index=False, float_format="%.9g")
    return {
        "q17_rows": len(valid),
        "clean_kepler": len(t),
        "first": t.min(),
        "last": t.max(),
        "rapid_samples": len(tt),
        "extrap_phase_error": m.frequency_error * abs(gg.mean() - m.reference_time),
    }


if __name__ == "__main__":
    root = Path(sys.argv[1])
    T, m = input_files(root)
    summary = gaia(root, T, m)
    summary.update(kepler(root, T, m))
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
