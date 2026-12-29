"""Unresolved ZTF test plus within-night control and energy-scale checks on CFHT."""

from predict import *


def stats(a):
    out = []
    for k, t in [("all", a), *list(a.groupby("year"))]:
        y = demean(t.mag.values, t.year.values)
        for pred in ["harmonic", "loss", "mid"]:
            x = demean(t[pred].values.astype(float), t.year.values)
            b = (x @ y) / (x @ x)
            score = x * (y - b * x)
            se = np.linalg.norm(
                np.bincount(t.night.values - t.night.min(), weights=score)
            ) / (x @ x)
            out.append([k, pred, len(t), t.night.nunique(), t.mid.sum(), b, se, b / se])
    return pd.DataFrame(
        out,
        columns=[
            "year",
            "predictor",
            "n",
            "nights",
            "mid_n",
            "delta_mag",
            "night_se",
            "ratio",
        ],
    )


def ztf():
    d = pd.read_csv(cache / "oid727201200026944")
    m = (d.catflags == 0) & (abs(d.mag - d.mag.median()) < 0.15)
    t = d[m].copy()
    t["bk"] = bary(t.mjd.values + t.exptime.values / 172800, (-116.86, 33.36, 1700))
    t["phase"] = phase(t.bk)
    t["night"] = t.mjd.astype(int)
    t["year"] = ((t.mjd - 58000) // 365.25).astype(int)
    t["loss"] = predict(t.bk.values)
    t["harmonic"] = -np.cos(2 * np.pi * t.phase)
    t["mid"] = abs(t.phase - 0.5) < 0.06
    results = stats(t)
    print(results.head(3), len(d), d.mjd.min(), d.mjd.max())
    results.to_csv("ztf.csv", index=False, float_format="%.8g")
    y = demean(t.mag.values, t.year.values)
    orbit = (t.bk.to_numpy() - 850) * R.f_ref + R.phase_at_850 / 2
    phases = np.arange(4000) / 4000
    predicted = demean(
        np.interp(orbit[:, None] + phases, X, Y, period=1), t.year.values
    )
    c = y @ predicted / np.sqrt((y @ y) * np.sum(predicted**2, axis=0))
    print("ZTF", np.max(c), phases[np.argmax(c)], c[0], (c >= c[0] - 1e-10).sum())
    t["y"] = y
    G = t.groupby((t.phase * 20).astype(int)).agg(
        {"y": ["mean", "sem", "size"], "loss": "mean"}
    )
    G.columns = ["change", "sem", "n", "predicted_loss"]
    G.to_csv("ztf_fold.csv", float_format="%.7g")
    pd.DataFrame({"shift": phases, "score": c}).iloc[::10].to_csv(
        "ztf_scan.csv", float_format="%.8g", index=False
    )


def amplitudes(A):
    rows = []
    for b, G in A.groupby("b"):
        loss = G.loss.values
        v = G.contrast.values
        coeff = np.polyfit(loss, v, 1)
        amp, base = -coeff[0], coeff[1]
        obs = G.in_eclipse
        rows.append(
            [
                b,
                len(G),
                min(loss),
                max(loss),
                base,
                amp,
                amp / base,
                obs.sum(),
                v[obs].mean(),
                v[~obs].mean(),
                1 - v[obs].mean() / v[~obs].mean(),
            ]
        )
    d = pd.DataFrame(
        rows,
        columns=[
            "filter",
            "n",
            "min_model",
            "max_model",
            "maximum",
            "amplitude",
            "fraction",
            "near_min",
            "inside",
            "outside",
            "observed_fraction",
        ],
    )
    d.to_csv("amplitudes.csv", index=False, float_format="%.8g")
    print(d.round(5).to_string(index=False))


def nights(A):
    # Obtain a separate estimate from each night. Remove each passband mean first.
    from itertools import product

    x = demean(A.loss.values, A.band.values)
    y = demean(A.contrast.values, A.band.values)
    rows = []
    for n, d in A.groupby("night"):
        a = demean(d.loss.values, d.band.values)
        b = demean(d.contrast.values, d.band.values)
        rows.append(
            [
                n,
                len(d),
                d.bk.mean(),
                "".join(sorted(set(d.b))),
                d.in_eclipse.sum(),
                a @ a,
                -a @ b,
                -a @ b / (a @ a) if a @ a > 1e-4 else np.nan,
            ]
        )
    g = pd.DataFrame(
        rows,
        columns=[
            "night",
            "n",
            "bkjd",
            "filters",
            "mid",
            "information",
            "cross",
            "slope",
        ],
    )
    print(g.round(6).to_string(index=False))
    g.to_csv("nights.csv", index=False, float_format="%.9g")
    vals = np.array(list(product([-1, 1], repeat=len(g)))) @ g.cross
    print("within night flip", sum(vals >= g.cross.sum() - 1.0e-12), len(vals))


if __name__ == "__main__":
    ztf()
    a = load()
    a = a[a.b != "u"]
    amplitudes(a)
    nights(a)
