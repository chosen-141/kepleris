"""Test time and amplitude predictions of a co-rotating source with a fading envelope."""

import numpy as np
import pandas as pd
from pathlib import Path
import argparse
from giant import ROOT, table
from scipy.optimize import least_squares


def summarize(cache, cadence, reduction, P):
    T, y, b, z = np.load(cache / f"corrected{cadence}_{reduction}.npy").T
    # No outside-rotation subtraction in primary estimates. Contrast four independent
    # 15 min bins per hour while allowing a floating baseline for each cycle.
    J = np.rint((T - 148) / P).astype(int)
    phase = (T - 148) / P - J
    center = 148 + J * P
    q = np.floor((phase + 0.5) * 24).astype(int)
    Q = J * 24 + q
    df = pd.DataFrame(dict(j=J, dt=T - center, q=q, y=y, z=z, Q=Q))
    binned = df.groupby("Q").agg(
        {
            "dt": "median",
            "j": "first",
            "q": "first",
            "y": "median",
            "z": "median",
            "Q": "size",
        }
    )
    binned = binned[binned.Q >= (25 if cadence == 20 else 4)]
    curves = []
    summary = []
    pred = []
    uncert = []
    for c in ["y", "z"]:
        series = binned.pivot(index="j", columns="q", values=c).dropna()
        basis = np.linspace(-0.5, 0.5, 24, endpoint=False) + 1 / 48
        B = series.to_numpy()
        # Mean-subtracted first Fourier coefficient.
        G = np.exp(2j * np.pi * basis) * 2 / 24
        H = B @ G
        A, B2, C = (H[series.index == j][0] for j in [0, 1, 2])
        avg = H[~series.index.isin([0, 1, 2])]
        off = np.mean(avg)
        for j, r in zip(series.index, H):
            summary.append(
                [
                    cadence,
                    reduction,
                    c,
                    j,
                    abs(r),
                    np.angle(r) * P / (2 * np.pi) + 148,
                    r.real,
                    r.imag,
                ]
            )
        for k in [1, 2]:
            r = [A, B2, C][k]
            ratio = (r - off) / (A - off)
            dt = np.angle(ratio) * P / (2 * np.pi)
            d = np.real((avg - off) * np.conj(A - off) / abs(A - off))
            pred.append(
                [
                    cadence,
                    reduction,
                    c,
                    k,
                    abs(A - off),
                    abs(r - off),
                    abs(ratio),
                    dt,
                    np.real((r - off) * np.conj(A - off) / abs(A - off)),
                    d.max(),
                    (d >= np.real((r - off) * np.conj(A - off) / abs(A - off))).sum(),
                    len(avg),
                ]
            )
        h = np.array([A, B2, C]) - off
        fac = np.abs(h[1:] / h[:-1])
        tau = -P / np.log(fac)
        predicted = np.abs(h[1]) ** 2 / abs(h[0])
        unc = np.abs(h[2]) - predicted
        uncert.append([cadence, reduction, c, *tau, abs(h[2]), predicted, unc])
        if c == "y":
            for j, line in series.loc[[0, 1, 2]].iterrows():
                for i, v in line.items():
                    curves.append([cadence, reduction, j, i, v])
    return summary, pred, uncert, curves


def profile(P):
    K = pd.read_csv(ROOT / "profile.csv")
    rows = []
    bench = []
    samples = []
    for tag in ["pdc20", "sap20", "pdc120", "sap120"]:
        t = K[tag + "_dt"].to_numpy()
        f = K[tag + "_flux"].to_numpy()
        n = K[tag + "_n"].to_numpy()
        # Exclude the impulsive onset. The first crest is fitted between +15 and +320 min.
        J = np.rint((t - 148) / P)
        m = (
            (t >= 15)
            & (t < 1080)
            & np.isfinite(t + f)
            & (n >= (7 if "120" not in tag else 1))
        )
        t, f, J = t[m], f[m], J[m].astype(int)
        X = t - 148 - J * P
        base = np.array([np.median(f[(J == j) & (abs(X) > 135)]) for j in [0, 1, 2]])
        rs = np.array([np.percentile(f[J == j], 95) for j in range(3)]) - base

        def fit(which):
            # A rotating, compact Lambertian patch has projected area proportional to
            # max(0,cos(phi)+b). Here b is cot(i) tan(latitude). Normalize its peak to 1.
            # The amplitude and its variation are exploratory phenomenological quantities.
            def calc(z):
                dt, b, amp, tau = z[:4]
                c = X - dt
                if which == "free_phase":
                    c = c - np.r_[0, z[9:11]][J]
                w = np.clip((b + np.cos(2 * np.pi * c / P)) / (1 + b), 0, None)
                envelope = amp * np.exp(-(t - 148) / tau)
                if which == "constant_lobes":
                    envelope = z[6:9][J]
                if which in ["free_scale", "free_phase"]:
                    envelope = z[6:9][J] * np.exp(-X / tau)
                if which == "monotone":
                    w = np.ones_like(t)
                return w * envelope + z[4] + z[5] * (t - 500) / 500

            init = [20, 0.55, rs[0], 200.0, np.median(base), 0, *rs, 0, 0]
            lo = [-75, -0.4, 0.25, 60, -0.15, -0.1, 0.4, 0.01, 0.001, -60, -60]
            hi = [75, 1.5, 5, 3000, 0.15, 0.1, 5, 1, 0.5, 60, 60]
            if which == "constant_lobes":
                init[3] = 3000
            npar = (
                6
                if which in ["single", "monotone"]
                else (11 if which == "free_phase" else 9)
            )

            def residual(x):
                return (calc(x) - f) / rs[J]

            res = least_squares(
                residual,
                init[:npar],
                bounds=(lo[:npar], hi[:npar]),
                x_scale="jac",
                max_nfev=1000,
            )
            return res.x, calc(res.x), np.sqrt(np.mean(res.fun**2))

        for name in [
            "single",
            "monotone",
            "free_scale",
            "constant_lobes",
            "free_phase",
        ]:
            p, y, err = fit(name)
            vals = list(p) + [np.nan] * (11 - len(p))
            if name in ["constant_lobes", "free_scale", "free_phase"]:
                vals[2] = np.nan
            if name == "constant_lobes":
                vals[3] = np.nan
            if name == "monotone":
                vals[0] = vals[1] = np.nan
            bench.append([tag, name, err, *vals])
            if tag == "pdc20" and name in ["single", "free_scale"]:
                samples.append(y)
        # Shape replication, predicting a 1- and 2-period shift from a smoothed first crest.
        # The floating offset and scale are refitted, the shift is fixed.
        g = J == 0
        for k in [1, 2]:
            h = (J == k) & (X >= -125) & (X <= 125)
            score = []
            for d in np.arange(-50, 51):
                tmp = np.interp(X[h] - d, X[g], f[g])
                s = np.corrcoef(tmp, f[h])[0, 1]
                score.append(s)
            rows.append([tag, k, h.sum(), score[50], np.argmax(score) - 50, max(score)])
        if tag == "pdc20":
            table(
                np.column_stack([t, J, f, *samples]),
                "min cycle y single free_scale",
                "models",
            )
    return bench, rows


def controls(cache, P):
    # Resample complete off-event cycles. Estimate a common
    # sensitivity scale from the measured complex Fourier coefficients.
    out = []
    for cad in (20, 120):
        for label in ("pdc", "sap"):
            r = pd.read_csv(ROOT / "cycles.csv")
            r = r[
                (r.cadence_s == cad) & (r.reduction == label) & (r.method == "y")
            ].set_index("cycle")
            H = r.real + 1j * r.imag
            valid = H[~H.index.isin([0, 1, 2])]
            z = (valid - valid.mean()).values
            h = (H.loc[[0, 1, 2]] - valid.mean()).values
            rng = np.random.default_rng(46471)
            draws = rng.choice(z, size=(20000, 3), replace=True)
            amp = np.abs(h[None, :] + draws)
            times = (
                np.angle((h[None, 1:] + draws[:, 1:]) / (h[None, :1] + draws[:, :1]))
                * P
                / (2 * np.pi)
            )
            factors = amp[:, 1:] / amp[:, :-1]
            tau = -P / np.log(factors)
            ratios = amp[:, 2] * amp[:, 0] / amp[:, 1] ** 2
            for term, x in zip(
                ["dt_b", "dt_c", "tau_ab", "tau_bc", "ratio"],
                [times[:, 0], times[:, 1], tau[:, 0], tau[:, 1], ratios],
            ):
                out.append([cad, label, term, *np.percentile(x, [2.5, 50, 97.5])])
    table(out, "cadence_s reduction parameter low median high", "sensitivity")


def run(cache):
    P = pd.read_csv(ROOT / "rotation.csv").iloc[2].period_min
    sets = [summarize(cache, c, r, P) for c in [20, 120] for r in ["pdc", "sap"]]
    cols = [
        "cadence_s reduction method cycle amplitude center real imag",
        "cadence_s reduction method cycle a1 a_k ratio delta_min aligned largest_control as_high n_control",
        "cadence_s reduction method tau_ab tau_bc observed_c predicted_c diff",
        "cadence_s reduction cycle bin y",
    ]
    names = ["cycles", "replicate", "decay", "phase_data"]
    for k in range(4):
        F = table(sum([q[k] for q in sets], []), cols[k], names[k])
        if k in [1, 2]:
            print(F.round(5).to_string(index=False))
    bench, rows = profile(P)
    print(
        table(
            bench,
            "data model relative_rmse center_shift b amplitude tau baseline slope a b_2 c dt_b dt_c",
            "visibility",
        )
        .query('data=="pdc20"')
        .round(4)
    )
    print(table(rows, "data cycle n fixed_r shift best_r", "morphology"))
    controls(cache, P)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("cache", type=Path)
    run(p.parse_args().cache)
