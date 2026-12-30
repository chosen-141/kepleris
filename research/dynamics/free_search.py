"""Time-ordered sinusoid search for structure beyond fixed conjunction clocks."""

import numpy as np
import pandas as pd

from obtain import D, read
from sample import readtimings
from waveform import residual


def best(n, y, inv):
    # Exact generalized least-squares floating-line periodogram on transit indices.
    a = n - n.min()
    L = np.ptp(n)
    N = 8 * (L + 1)
    t = (a - a.mean()) / L
    X = np.column_stack((np.ones_like(t), t)) * inv[:, None]
    w = residual(X, y * inv)

    def fft(val):
        b = np.bincount(a, weights=val, minlength=N)
        return np.fft.fft(b)

    f = fft(w * inv)
    g = fft(inv * inv)
    h = fft(inv * inv * t)
    k = np.arange(int(np.ceil(2 * N / L)), N // 2 - 1)
    if not len(k):
        return
    xs = np.array([-g[k].imag, -h[k].imag])
    xc = np.array([g[k].real, h[k].real])
    A = np.linalg.inv(X.T @ X)
    ss = (g[0].real - g[2 * k].real) / 2 - np.sum(xs * (A @ xs), axis=0)
    cs = -g[2 * k].imag / 2 - np.sum(xc * (A @ xs), axis=0)
    cc = (g[0].real + g[2 * k].real) / 2 - np.sum(xc * (A @ xc), axis=0)
    d = ss * cc - cs * cs
    s, c = -f[k].imag, f[k].real
    gain = np.divide(
        s * s * cc + c * c * ss - 2 * s * c * cs,
        d,
        where=(d > 1.0e-6 * g[0].real ** 2),
        out=np.zeros_like(d),
    )
    l = gain.argmax()
    if gain[l] <= 0:
        return
    return k[l] / N, len(k)


def predict(n, y, e, f, train):
    n = n - n[train].min()
    out = {}
    phi = 2 * np.pi * n * f
    F = np.column_stack((np.sin(phi), np.cos(phi)))
    for key, ix in [("early", train), ("late", ~train)]:
        tt = (n[ix] - n[ix].mean()) / np.ptp(n[ix])
        inv = 1 / np.maximum(e[ix], 0.5 * np.median(e[ix]))
        # Winsorization is local to the data split.
        x = y[ix]
        lim = 5 * max(np.median(e[ix]), 1.4826 * np.median(abs(x - np.median(x))))
        x = np.median(x) + np.clip(x - np.median(x), -lim, lim)
        Z = np.column_stack((np.ones_like(tt), tt)) * inv[:, None]
        w = residual(Z, x * inv)
        A = residual(Z, F[ix] * inv[:, None])
        amp = np.linalg.lstsq(A, w, rcond=1.0e-8)[0]
        if key == "early":
            ab = amp
        m = A @ ab
        J = m @ m
        if J < 1.0e-10:
            return
        beta = m @ w / J
        noise = w - m * beta
        se = max(
            1.0,
            np.sqrt((noise @ noise) / (len(m) - 4)),
            np.sqrt(len(m) / (len(m) - 4) * np.sum(m * m * noise * noise) / J),
        )
        score = beta * np.sqrt(J) / se
        out.update(
            {
                key + "_n": sum(ix),
                key + "_amp": np.linalg.norm(amp),
                key + "_z": score,
                key + "_scatter": se,
            }
        )
        if key == "late":
            out.update(
                beta=beta,
                phase_cos=(ab @ amp)
                / (np.linalg.norm(ab) * np.linalg.norm(amp) + 1.0e-15),
                gain=1 - (w - m) @ (w - m) / (w @ w + 1.0e-14),
                leverage=np.max(m * m) / J,
            )
    out.update(strength=min(out["early_z"], out["late_z"]))
    return out


def metadata():
    k = pd.read_csv(D / "koi.csv", low_memory=False)
    k = k[
        ~k.koi_disposition.eq("FALSE POSITIVE")
        & k.koi_period.gt(0.25)
        & k.koi_duration.gt(0)
    ].copy()
    k["KOI"] = k.kepoi_name.str[1:].astype(float)
    h = read("htt")
    ofir = read("ofir1")
    m = pd.read_csv(D / "masses", low_memory=False)
    r = read("mcrot")
    s = read("summary").set_index("KOI")
    s.index = s.index.astype(float)
    k["V"] = k.KOI.isin(h[h.V.eq("V")].KOI.astype(float))
    k["Ofir"] = k.KOI.isin(ofir.KOI.astype(float))
    k["TTV"] = k.kepler_name.isin(m[m.ttv_flag.eq(1)].pl_name)
    k["tag"] = k.V | k.Ofir | k.TTV
    k["t0"] = k.koi_time0bk
    k["p"] = k.koi_period
    k["prot"] = k.kepid.map(
        pd.Series(
            pd.to_numeric(r.Prot, errors="coerce").values, index=r.KIC.astype(int)
        )
    )
    k["published_peak"] = k.KOI.map(pd.to_numeric(s.PSPer, errors="coerce"))
    return k


def test_archive(tag, k):
    _, obs = readtimings(tag)
    ko = k.set_index("KOI")
    planned = {i: dict(zip(g.KOI, g.p)) for i, g in k.groupby("kepid")}
    for label, g in obs.groupby("KOI"):
        if label not in ko.index or len(g) < 36:
            continue
        d = ko.loc[label]
        t, n, y, e = g[["t", "N", "y", "e"]].to_numpy().T
        n = n.astype(int)
        per, ep = np.polyfit(n, t, 1)
        if (
            abs(per / d.p - 1) > 0.002
            or abs(((ep - d.t0) / per + 0.5) % 1 - 0.5) > 0.13
        ):
            continue
        use = e <= 10 * np.median(e)
        t, n, y, e = t[use], n[use], y[use], e[use]
        train = t < 1080
        if train.sum() < 24 or (~train).sum() < 12:
            continue
        x = y[train]
        j = e[train]
        lim = 5 * max(np.median(j), 1.4826 * np.median(abs(x - np.median(x))))
        x = np.median(x) + np.clip(x - np.median(x), -lim, lim)
        res = best(n[train], x, 1 / np.maximum(j, 0.5 * np.median(j)))
        if res is None:
            continue
        f, K = res
        out = predict(n, y, e, f, train)
        if not out:
            continue

        def alias(q, per=per, f=f, n=n):
            a = np.arange(1, 6) * per / q
            return np.min(abs(abs(a - a.round()) - f)) * np.ptp(n)

        c = [alias(q) for z, q in planned[d.kepid].items() if z != label]
        out.update(
            koi=label,
            kic=d.kepid,
            planet=d.kepler_name,
            kind=d.koi_disposition,
            tag=d.tag,
            V=d.V,
            Ofir=d.Ofir,
            TTV=d.TTV,
            period=d.p,
            ttv_period=per / f,
            early_grid=K,
            near_neighbor=min(c) if c else np.nan,
            nearest_cadence=alias(29.4244 / 1440),
            rotation=alias(d.prot),
            published_peak=d.published_peak,
            coverage=t.max() - t.min(),
            n=len(t),
        )
        yield out


def main():
    k = metadata()
    results = []
    for tag in ["hol", "rowe"]:
        r = pd.DataFrame(test_archive(tag, k))
        r = r.sort_values("strength", ascending=False)
        r.to_csv(D / f"free_{tag}.csv", index=False, float_format="%.9g")
        for group, d in [("all", r), ("untagged", r[~r.tag])]:
            print(
                tag,
                group,
                len(d),
                sum(d.n),
                d.kic.nunique(),
                d.early_grid.sum(),
                flush=True,
            )
            print(
                d[
                    [
                        "koi",
                        "planet",
                        "n",
                        "ttv_period",
                        "early_z",
                        "late_z",
                        "phase_cos",
                        "beta",
                        "near_neighbor",
                        "nearest_cadence",
                        "published_peak",
                    ]
                ]
                .head(14)
                .round(3)
                .to_string(index=False),
                flush=True,
            )
            cut = d[
                (d.early_z >= 4)
                & (d.late_z >= 3)
                & (d.phase_cos >= 0.8)
                & (d.gain > 0)
                & (d.leverage < 0.25)
            ]
            results.append(
                {
                    "timings": tag,
                    "group": group,
                    "KOIs": len(d),
                    "hosts": d.kic.nunique(),
                    "events": d.n.sum(),
                    "early_events": d.early_n.sum(),
                    "frequencies": d.early_grid.sum(),
                    "selected": len(cut),
                }
            )
        save = r[(r.early_z >= 4) | (r.strength >= 2.75)].copy()
        cols = [
            "kic",
            "koi",
            "planet",
            "period",
            "ttv_period",
            "tag",
            "early_n",
            "late_n",
            "early_amp",
            "early_z",
            "late_amp",
            "late_z",
            "beta",
            "phase_cos",
            "gain",
            "leverage",
            "near_neighbor",
            "nearest_cadence",
            "rotation",
            "published_peak",
        ]
        save[cols].to_csv(f"free_{tag}.csv", index=False, float_format="%.7g")
    pd.DataFrame(results).to_csv("free_counts.csv", index=False)


if __name__ == "__main__":
    main()
