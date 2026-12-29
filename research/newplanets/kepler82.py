"""Can a short-period timing component identify the known outer companion of Kepler-82?"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from acquire import HERE


def basis(t, beat, kind="fixed"):
    u = (t - 800) / 750
    if kind == "quartic":
        return np.vander(u, 5, increasing=True)
    return np.stack(
        [
            np.ones(len(u)),
            u,
            np.sin(2 * np.pi * t / beat),
            np.cos(2 * np.pi * t / beat),
        ],
        axis=1,
    )


def modes(t, f):
    angle = 2 * np.pi * f * t
    return np.column_stack([np.cos(angle), np.sin(angle)])


def fit(t, y, e, P, beat, F=None, kind="fixed"):
    if F is None:
        F = np.linspace(1 / 480, 1 / (2.025 * P), 1600)
    H = basis(t, beat, kind)
    hw = H / e[:, None]
    q = np.linalg.qr(hw, mode="reduced")[0]
    resid = (y / e) - q @ (q.T @ (y / e))

    def loss(f):
        A = modes(t, f) / e[:, None]
        A -= q @ (q.T @ A)
        c = np.linalg.lstsq(A, resid, rcond=None)[0]
        return np.sum((resid - A @ c) ** 2)

    angle = 2 * np.pi * F[:, None] * t
    W = np.stack([np.cos(angle), np.sin(angle)], axis=-1) / e[None, :, None]
    W -= q @ (q.T @ W)
    M = np.linalg.qr(W, mode="reduced")[0].transpose(0, 2, 1)
    score = np.sum((M @ resid) ** 2, axis=1)
    k = score.argmax()
    result = minimize_scalar(
        loss,
        bounds=(F[max(0, k - 1)], F[min(len(F) - 1, k + 1)]),
        method="bounded",
        options={"xatol": 1e-12},
    )
    f = result.x
    A = np.column_stack([H, modes(t, f)])
    b = np.linalg.lstsq(A / e[:, None], y / e, rcond=None)[0]
    alt = np.linalg.lstsq(hw, y / e, rcond=None)[0]
    return {
        "f": f,
        "b": b,
        "alt": alt,
        "base": H @ alt,
        "pred": A @ b,
        "chi0": resid @ resid,
        "chi": result.fun,
        "amp": np.linalg.norm(b[-2:]),
        "resid": resid,
        "M": M,
        "F": F,
        "score": score,
    }


def generate(root):
    r = pd.read_csv(HERE / "timing.csv").query("kic==7366258").iloc[0]
    # The cached extract may be recreated directly from the Vizier table.
    with (root / "times").open() as f:
        lines = [line for line in f if line.split("\t")[0].strip() == "880.02"]
    import io

    raw = pd.read_csv(
        io.StringIO("".join(lines)),
        sep="\t",
        header=None,
        usecols=[0, 1, 2, 3, 4, 5, 12, 13],
    )
    raw.columns = ["KOI", "N", "tn", "O-C", "e_O-C", "f_O-C", "Out", "Over"]
    d = raw[
        (raw.Out == 0) & (raw.Over == 0) & (raw["f_O-C"] != "*") & (raw["e_O-C"] > 0)
    ]
    t, y, e = d.tn.values + 67, d["O-C"].values, d["e_O-C"].values
    P = r.period2
    other = pd.read_csv(root / "ps").query('pl_name=="Kepler-82 f"').iloc[0]
    target = other.pl_orbper
    beat = r.beat_d

    def table(kind):
        b = fit(t, y, e, P, beat, kind=kind)
        est = b["f"]
        sel = t < 1100.0
        old = fit(t[sel], y[sel], e[sel], P, beat, kind=kind)
        H = basis(t, beat, kind)
        forecast = np.column_stack([H, modes(t, old["f"])]) @ old["b"]
        baseline = H @ old["alt"]

        def rms(x):
            return np.mean(x * x) ** 0.5

        y0 = rms((y - baseline)[~sel])
        y1 = rms((y - forecast)[~sel])
        residuals = []
        for i in range(len(t)):
            m = np.arange(len(t)) != i
            alt = fit(t[m], y[m], e[m], P, beat, kind=kind)
            residuals.append(1 / (1 / P - alt["f"]))
        z = np.array(residuals)
        jack = np.std(z) * np.sqrt(len(z) - 1)
        row = [
            kind,
            len(t),
            1 / est,
            b["amp"],
            b["chi0"],
            b["chi"],
            1 / (1 / P - est),
            1 / (1 / P + est),
            jack,
            z.min(),
            z.max(),
            1 / old["f"],
            y0,
            y1,
        ]
        return b, row

    b, row = table("fixed")
    a, poly = table("quartic")
    df = pd.DataFrame(
        [row, poly],
        columns=[
            "baseline",
            "n",
            "short_d",
            "amplitude_min",
            "chi2_before",
            "chi2_after",
            "exterior_d",
            "interior_d",
            "exterior_jackknife",
            "lo_delete",
            "hi_delete",
            "early_short_d",
            "forecast_before_min",
            "forecast_after_min",
        ],
    )
    print(df.to_string(index=False))
    df.to_csv(HERE / "inference82.csv", index=False, float_format="%.10g")
    epochs = pd.DataFrame(
        {
            "bkjd": t,
            "observed_min": y,
            "err_min": e,
            "base": b["base"],
            "full": b["pred"],
            "quartic_base": a["base"],
            "quartic_full": a["pred"],
        }
    )
    epochs.to_csv(HERE / "transit82.csv", index=False, float_format="%.9g")
    # Exact conditional input residuals. Permuting their order neglects serial correlation.
    rng = np.random.default_rng(8216)
    summary = {
        "published_outer_days": float(target),
        "predicted_synodic": 1 / (1 / P - 1 / target),
        "draws": 10000,
    }
    for name, z in [("fixed", b), ("quartic", a)]:
        null = np.empty(10000)
        M = z["M"].reshape(-1, len(t))
        for k in range(0, 10000, 200):
            vals = rng.permuted(np.broadcast_to(z["resid"], (200, len(t))), axis=1)
            w = (M @ vals.T).reshape(len(z["F"]), 2, 200)
            null[k : k + 200] = (w**2).sum(axis=1).max(axis=0)
        summary[name] = {
            "peak": float(z["score"].max()),
            "equal_or_greater": int(sum(null >= z["score"].max())),
            "null99": float(np.percentile(null, 99)),
        }
    print(summary)
    (HERE / "null82.json").write_text(json.dumps(summary, indent=2) + "\n")
    np.savez(root / "period82.npz", f=b["F"], fixed=b["score"], poly=a["score"])


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
