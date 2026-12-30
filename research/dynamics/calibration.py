"""Robustness to extraction and pulsation fitting, sham events and real light-curve injections."""

from types import SimpleNamespace

import numpy as np
import pandas as pd

from individual import DT, groups, match, mean_shape, response
from photometry import baseline, near, raw
from pulsator import local, oscillate, whiten
from waveform import residual


def fix_planet(u, shape):
    return SimpleNamespace(
        **dict(
            u._asdict(),
            p=shape["period"],
            t0=shape["t_mid"] - shape["mid_n"] * shape["period"],
            h=shape["duration_h"] / 24,
        )
    )


def controls(data, u, v, s, dt=DT, limb=0.26):
    rows = groups(data, u, dt)
    fit = fix_planet(u, s)
    rec = []
    for r in rows:
        h = fit.h
        out = {
            "koi": u.KOI,
            "epoch": r["n"],
            "quarter": int(r["quarter"]),
            "t": r["t"],
            "sigma_ppm": r["sig"],
            "npt": len(r["x"]),
        }
        center = fit.t0 + r["n"] * fit.p - r["t"]
        z = mean_shape(r["x"] - center, h, s["ingress"], limb, dt) * r["inv"]
        z = -residual(r["B"], z)
        a = z @ r["mat"] / (z @ z)
        out.update(raw=a[0], pulse=a[1], principal=a[2], clean=a[0] - a[1])
        rec.append(out)
    return pd.DataFrame(rec)


def event_depth(data, u, v, s, offset):
    t, y, m, _m1, _e, _q, _c, _o, _ps = data
    shifted = fix_planet(u, s)
    shifted.t0 += offset * u.p
    g = [v] if not offset else [u, v]
    z = []
    for n, j, x in local(t, shifted, g):
        P = mean_shape(x, shifted.h, s["ingress"], 0.26, DT)
        b = residual(np.column_stack((np.ones_like(x), x)), P)
        if b @ b < 1:
            continue
        z.append(-b @ (y[j] - m[j]) / (b @ b))
    if len(z) < 20:
        return
    return {
        "koi": u.KOI,
        "offset": offset,
        "n": len(z),
        "depth": np.mean(z),
        "se": np.std(z, ddof=1) / np.sqrt(len(z)),
    }


def mask_controls(data, v, u, s):
    # Keep primary masked in all trials. Redo pulsation fitting with ONLY
    # the sham secondary's windows protected, as for the real secondary.
    t, y, e, q, c = raw()
    out = []
    for delta in [0.0, 0.5, *[l / 80 for l in range(5, 76) if l != 40]]:
        p = SimpleNamespace(**dict(u._asdict(), t0=u.t0 + delta * u.p))
        z, o = baseline(t, y, q, [v, p])
        m, m1 = oscillate(t, z, q, o)
        a = event_depth((t, z, m, m1, e, q, c, o, [v, u]), u, v, s, delta)
        if a:
            out.append(a)
    return pd.DataFrame(out)


def test_inject(data, u, v, s, base):
    t, y, m, m1, e, q, c, o, ps = data
    fit = fix_planet(u, s)
    x = near(t, fit)
    phi = 2 * np.pi * ((t - x - v.t0) / v.p % 1)
    b = response(base, u, v, "clean_fit")
    out = []
    for amp in [2, 10, 20]:
        for k in [0, 1, 2, 3]:
            a = k * np.pi / 2
            delay = amp * np.sin(phi * 2 + a)
            dy = s["depth"] * (
                mean_shape(x, fit.h, s["ingress"], 0.26, DT)
                - mean_shape(x - delay / 1440, fit.h, s["ingress"], 0.26, DT)
            )
            # Strictly contained inside the mask, so both fitted baselines and pulsation models are invariant.
            assert np.max(abs(dy[o])) < 1.0e-9
            d = (t, y + dy, m, m1, e, q, c, o, ps)
            _rows, _fit2, g = match(d, u, v)
            x1 = response(g, u, v, "clean_fit")
            c1 = x1["sine_min"] - b["sine_min"]
            c2 = x1["cos_min"] - b["cos_min"]
            out.append(
                {
                    "amp": amp,
                    "phase_deg": 90 * k,
                    "sine_in": amp * np.cos(a),
                    "cos_in": amp * np.sin(a),
                    "sine_out": c1,
                    "cos_out": c2,
                    "recovered": np.hypot(c1, c2),
                    "frac": np.hypot(c1, c2) / amp,
                }
            )
    return pd.DataFrame(out)


def robustness():
    methods = [
        ("main", {}, {}, 0.26),
        ("SAP", {"source": "SAP_FLUX"}, {}, 0.26),
        ("three_modes", {"n": 3, "drift": 3}, {}, 0.26),
        ("many_modes", {"n": 24, "drift": 12, "days": 18}, {}, 0.26),
        ("alias", {"n": 14, "drift": 12, "days": 11, "method": "alias"}, {}, 0.26),
        ("long_segments", {"days": 40}, {}, 0.26),
        ("short_segments", {"days": 11}, {}, 0.26),
        ("quadratic", {}, {"degree": 2, "win": 0.9}, 0.26),
        ("no_limb", {}, {}, 0.0),
        ("strong_limb", {}, {}, 0.45),
    ]
    allrows = []
    events = []
    responses = []
    for name, opt, opts, limb in methods:
        data = whiten(**opt)
        for k, u in enumerate(data[-1]):
            v = data[-1][1 - k]
            _r, s, g = match(
                data, u, v, produce=(k == 0), limb=limb, amp0=38 if k else 370, **opts
            )
            m = data[1] - data[2]
            s.update(method=name, outside_ppm=np.std(m[data[-2]]))
            allrows.append(s)
            if not k:
                for z in ["clean_fit", "raw_fit", "synthetic_fit"]:
                    ans = response(g, u, v, z)
                    ans["method"] = name
                    responses.append(ans)
            print(
                name,
                u.KOI,
                s["n"],
                s["depth"],
                s["period"],
                s["duration_h"],
                flush=True,
            )
            if name == "main":
                events.append(controls(data, u, v, s))
                if not k:
                    in_args = (data, u, v, s, g)
                else:
                    mask_args = (data, v, u, s)
    pd.DataFrame(allrows).to_csv("shapes.csv", index=False, float_format="%.12g")
    pd.DataFrame(responses).to_csv(
        "sine_controls.csv", index=False, float_format="%.8g"
    )
    pd.concat(events).to_csv("koi972_depths.csv", index=False, float_format="%.11g")
    inj = test_inject(*in_args)
    inj.to_csv("timing_injections.csv", index=False, float_format="%.8g")
    print(inj)
    d = mask_controls(*mask_args)
    d.to_csv("sham_depths.csv", index=False, float_format="%.7g")
    print(d.nlargest(4, "depth"))


if __name__ == "__main__":
    robustness()
