"""Blind Kepler prediction, CFHT contrasts, controls and time-block checks."""

from hst import *
from scipy.ndimage import median_filter
from scipy.stats import pearsonr
from scipy.optimize import minimize_scalar
from scipy.signal import savgol_filter


def truth():
    # Build an eclipse-loss template on Kepler alone, with one multiplicative response per piece.
    d = fits.getdata(cache / "iris2569880.fits")
    t, y = d["TIME"].astype(float), d["CORRECTED_FLUX"].astype(float)
    m = np.isfinite(t + y)
    t, y = t[m], y[m]
    u = (t - 850) * R.f_ref + R.phase_at_850 / 2
    z = []
    for i in np.unique(np.floor((t - 130) / 35)):
        ix = np.floor((t - 130) / 35) == i
        if ix.sum() < 400:
            continue
        v = y[ix]
        v = v - np.median(v)
        v = np.clip(v, -10 * np.median(abs(v)), 10 * np.median(abs(v)))
        c = np.cos(4 * np.pi * u[ix])
        scale = 2 * np.mean(c * v)
        if scale <= 0:
            continue
        z.append(np.stack([u[ix] % 1, -v / scale], axis=1))
    ph, loss = np.concatenate(z).T
    vals = (
        pd.DataFrame({"bin": (ph * 160).astype(int), "loss": loss})
        .groupby("bin")
        .loss.median()
    )
    assert len(vals) == 160
    s = savgol_filter(vals, 9, 3, mode="wrap")
    s = (s - s.min()) / np.ptp(s)
    return (np.arange(160) + 0.5) / 160, s


def predict(t, delta=0):
    p = (t - 850) * R.f_ref + R.phase_at_850 / 2 + delta
    return np.interp(p, X, Y, period=1)


def load():
    a = pd.read_csv("cfht.csv")
    a["night"] = np.floor(a.bk).astype(int)
    a["b"] = a.band.str[0]
    a["q"] = ((a.bk - 850) * R.f_ref + R.phase_at_850 / 2) % 1
    a["parity"] = (a.q >= 0.5).astype(int)
    a["loss"] = predict(a.bk.values)
    a["harmonic"] = -np.cos(2 * np.pi * a.phase)
    a["in_eclipse"] = abs(a.phase - 0.5) < 0.06
    return a


def demean(z, g):
    a = z.copy()
    for k in np.unique(g):
        a[g == k] -= a[g == k].mean(axis=0)
    return a


def fit(z, x, g):
    x = demean(x, g)
    y = demean(z, g)
    v = x @ x
    if v < 1.0e-9:
        return (np.nan,) * 2
    return -x @ y / v, -x @ y / np.sqrt(v * (y @ y))


def report(A):
    rows = []
    print(
        A.groupby(["b", "night", "parity"])
        .agg(
            {
                "id": "size",
                "phase": ["min", "max"],
                "contrast": ["min", "max"],
                "scatter": "median",
                "width": "median",
            }
        )
        .round(4)
        .to_string()
    )
    for key, D in [
        ("all", A),
        ("sharp", A[A.width < 5]),
        ("griz", A[A.b != "u"]),
        ("gr", A[A.b.isin(["r", "g"])]),
        *list(A.groupby("b")),
    ]:
        for kind in ["harmonic", "in_eclipse", "loss"]:
            for metric in ["contrast", "ap", "control"]:
                x = D[kind].to_numpy(float)
                y = D[metric].to_numpy()
                g = D.band.to_numpy()
                slope, corr = fit(y, x, g)
                jack = []
                for b in np.unique(D.night):
                    m = D.night.values != b
                    jack.append(fit(y[m], x[m], g[m])[0])
                se = np.std(jack) * np.sqrt(len(jack) - 1)
                rows.append(
                    [
                        key,
                        kind,
                        metric,
                        len(x),
                        D.in_eclipse.sum(),
                        len(jack),
                        slope,
                        se,
                        corr,
                        np.min(jack),
                        np.max(jack),
                    ]
                )
    z = pd.DataFrame(
        rows,
        columns=[
            "subset",
            "predictor",
            "metric",
            "n",
            "mid",
            "nights",
            "amplitude",
            "se",
            "correlation",
            "loo_min",
            "loo_max",
        ],
    )
    z.to_csv("fixed.csv", index=False, float_format="%.8g")
    print(
        z[(z.metric == "contrast") & (z.predictor == "loss")]
        .round(5)
        .to_string(index=False)
    )
    print(z[(z.subset == "griz")].round(5).to_string(index=False))


def shifts(D):
    rng = np.random.default_rng(67671)
    shifts = np.arange(4000) / 4000
    out = []
    scan = []
    for key, A in [
        ("all", D),
        ("griz", D[D.b != "u"]),
        ("gr", D[D.b.isin(["g", "r"])]),
    ]:
        y = demean(A.contrast.to_numpy(), A.band.to_numpy())
        t = A.q.to_numpy()

        def metric(d, groups):
            a = demean(np.interp(t[:, None] + d, X, Y, period=1), groups)
            return -y @ a / np.sqrt((y @ y) * (a * a).sum(0))

        same = metric(shifts[None, :], A.band.to_numpy())
        rev = metric(np.array([[0.5]]), A.band.to_numpy())[0]
        _, ni = np.unique(A.night, return_inverse=True)
        perm = []
        for j in range(50):
            delta = rng.random((ni.max() + 1, 2000))[ni]
            perm.extend(metric(delta, A.band.to_numpy()))
        out.append(
            [
                key,
                len(A),
                same[0],
                rev,
                same.max(),
                shifts[same.argmax()],
                sum(same >= same[0] - 1e-12),
                len(same),
                sum(np.array(perm) >= same[0]),
                len(perm),
            ]
        )
        scan.extend([[key, x, v] for x, v in zip(shifts[::20], same[::20])])
    z = pd.DataFrame(
        out,
        columns=[
            "subset",
            "n",
            "at_zero",
            "swap",
            "best",
            "shift",
            "n_as_good",
            "grid",
            "scrambled_as_good",
            "scrambles",
        ],
    )
    print(z.to_string(index=False))
    z.to_csv("permutation.csv", index=False, float_format="%.8g")
    pd.DataFrame(scan, columns=["subset", "shift", "correlation"]).to_csv(
        "phase_scan.csv", index=False, float_format="%.8g"
    )


if __name__ == "__main__":
    X, Y = truth()
    pd.DataFrame(dict(phase=X, loss=Y)).to_csv(
        "template.csv", index=False, float_format="%.9g"
    )
    a = load()
    report(a)
    shifts(a)
else:
    X, Y = pd.read_csv("template.csv").values.T
