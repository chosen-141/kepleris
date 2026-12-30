"""Direct local fit against discontinuity and decay alternatives."""

import numpy as np
import pandas as pd

from acquire import ROOT
from morphology import judge, trapezoid
from scan import CUT, DT, distance, load, load_catalog


def contrast(X, m, r, inject=None):
    h = DT * r.width
    i, j = np.searchsorted(X[0], r.bk + np.array([-2.4, 2.4]) * h)
    use = m[i:j] & (X[3, i:j] == r.q) & ((X[0, i:j] < CUT) == (r.bk < CUT))
    data = X[:, i:j][:, use]
    t, y, b = data[:3]
    x = (t - r.bk) / h
    f = np.column_stack([y, b])
    f = (1 - f / np.median(f, axis=0)) * 1e6 * r.sign
    if inject is not None:
        f += r.sign * inject[i:j][use, None]
    basis = np.column_stack([x * 0 + 1, x, x * x])
    q = np.linalg.qr(basis)[0]
    g = f - q @ (q.T @ f)
    sig2 = np.sum(g * g, axis=0)

    def test(shape, free=False):
        den = (shape**2).sum(axis=1) - ((shape @ q) ** 2).sum(axis=1)
        score = shape @ g
        score = score if free else np.maximum(score, 0)
        a = score / np.maximum(den, 1e-9)[:, None]
        return np.maximum(1.0e-6, sig2[None, :] - a * score), a

    # Exposure-integrated transit, centers and durations on a local grid.
    v0, d0 = np.meshgrid(np.linspace(-0.31, 0.31, 17), np.linspace(0.65, 1.35, 11))
    v = v0.reshape(-1, 1)
    d = d0.reshape(-1, 1)
    T = trapezoid((x[None, :] - v) / d, r.width * d)
    tr, ta = test(T)
    i0 = tr[:, 0].argmin()
    # Instrument step and recovery, isolated spikes and post-flare decay.
    knots = x[abs(x) < 1.55]
    du = x[None, :] - knots[:, None]
    B = (du >= 0).astype(float)
    shapes = [B] + [
        B * np.exp(-np.maximum(du, 0) / tau) for tau in [0.035, 0.12, 0.35, 1.2]
    ]
    alt = np.concatenate(shapes)
    ar, _ = test(alt, True)
    af = ar.min(axis=0)
    i1 = ar[:, 0].argmin()
    out = {}
    for i, name in enumerate(["pdc", "sap"]):
        out["vs_" + name] = len(x) * np.log(af[i] / tr[i0, i])
        out["d_" + name] = ta[i0, i]
    out["t0"] = r.bk + h * v[i0, 0]
    out["hours"] = 24 * h * d[i0, 0]
    out["jump"] = r.bk + h * knots[i1 % len(knots)]
    out["tau_h"] = 24 * h * np.array([np.inf, 0.035, 0.12, 0.35, 1.2])[i1 // len(knots)]
    out["span"] = len(t)
    out["shoulder"] = min((x < -0.65).sum(), (x > 0.65).sum()) / r.width
    out["clean"] = bool(
        out["vs_pdc"] >= 10
        and out["vs_sap"] > 0
        and 0.5 < out["d_sap"] / max(out["d_pdc"], 0.01) < 1.5
    )
    return out


def run():
    kois, tt = load_catalog()
    for f in sorted(ROOT.glob("*.count")):
        k = int(f.stem)
        out = ROOT / f"{k}.comp"
        if out.is_file():
            continue
        X = load(k, True)
        m = distance(X[0], kois[k], tt) > 1
        E = pd.read_csv(ROOT / f"{k}.single")
        rows = []
        for r in E.itertuples():
            z = judge(X, m, r)
            if r.z >= 5.8:
                z.update(contrast(X, m, r))
            rows.append(z)
        pd.concat([E, pd.DataFrame(rows)], axis=1).to_csv(
            out, index=False, float_format="%.10g"
        )
        print(k, flush=True)


if __name__ == "__main__":
    run()
