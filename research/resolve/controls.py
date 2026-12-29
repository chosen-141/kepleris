"""Held-position tests for the faint component and image-level injection controls."""

from predict import *
from scipy.ndimage import map_coordinates
from scipy.linalg import lstsq
from scipy.stats import t as student_t


def load_images(D):
    out = []
    trial = []
    images = []
    curves = []
    real = []
    Y, X = np.mgrid[-14:15, -14:15]
    r = np.hypot(X, Y)
    for p in D.itertuples():
        a = np.load(cache / (p.id + "_fit.npz"))
        V = a["V"].astype(float)
        ok = a["ok"]
        idx = a["idx"]
        peak = a["peak"]
        dx, dy = a["offset"]
        Q = a["ratios"]
        ramp = a["ramp"]
        for j in np.flatnonzero(ok | (idx == 0)):
            out.append(
                [
                    p.id,
                    idx[j],
                    Q[j],
                    ramp[j],
                    peak[j] * V[j, r < 4].sum(),
                    V[j, 14, 14] * peak[j],
                ]
            )
        T = np.median(V[ok], axis=0)
        dT = np.gradient(T)
        reg = r <= 11
        A = np.stack([T, *dT, X, Y, np.ones_like(X)])[:, reg].T
        w = 1 / np.sqrt(0.1 + np.maximum(0, T[reg]))
        # Competing positions around the bright star, projected off its profile and nuisance columns.
        B = np.linalg.qr(A * w[:, None])[0]

        def residual(x):
            return x - B @ (B.T @ x)

        R = residual(V[:, reg].T * w[:, None])
        theta = 2 * np.pi * np.arange(48) / 48
        u, v = (
            dx * np.cos(theta) - dy * np.sin(theta),
            dy * np.cos(theta) + dx * np.sin(theta),
        )
        C = map_coordinates(
            T, [Y[reg, None] - v + 14, X[reg, None] - u + 14], order=3, mode="nearest"
        )
        templates = residual(C * w[:, None])
        Z = R.T @ templates / np.sum(templates**2, axis=0)
        curves.append(Z[0] - np.median(Z[ok], axis=0))
        # Force fixed and varying secondaries on *other* stars at the same displacement.
        # Each injected image uses a template from the opposite half of the comparison set.
        for j in (0, 1):
            ref = ok & (idx % 2 == j)
            test = ok & ~ref
            if ref.sum() < 4 or not test.any():
                continue
            E = np.median(V[ref], axis=0)
            S = map_coordinates(E, [Y - dy + 14, X - dx + 14], order=3, mode="nearest")
            # Independent PSF from remaining test stars, excluding the injected source.
            for k in np.where(test)[0]:
                other = ok & (idx != idx[k])
                T0 = np.median(V[other], axis=0)
                S0 = map_coordinates(
                    T0, [Y - dy + 14, X - dx + 14], order=3, mode="nearest"
                )
                M = np.stack([T0, S0, *np.gradient(T0), X, Y, np.ones_like(X)])[
                    :, reg
                ].T
                D0 = np.stack(
                    [V[k], V[k] + 0.02 * S, V[k] + (0.02 - 0.01 * p.loss) * S]
                )[:, reg].T
                coef = np.linalg.lstsq(M * w[:, None], D0 * w[:, None], rcond=None)[0]
                trial.append([p.id, int(idx[k]), *(coef[1] / coef[0])])
    fluxes = pd.DataFrame(out, columns=["id", "idx", "psf", "mirror", "counts", "peak"])
    tests = pd.DataFrame(trial, columns=["id", "idx", "blank", "constant", "variable"])
    return fluxes, tests, np.asarray(curves)


def projected(Z, keys):
    A = pd.get_dummies(Z[keys].astype(str).agg("_".join, axis=1)).to_numpy(float)
    return A


def effect(
    D, indicator="loss", metric="contrast", blocks=["band"], cov=[], scale=False
):
    x = D[indicator].to_numpy(float)
    y = D[metric].to_numpy(float)
    A = projected(D, blocks)
    if cov:
        for c in cov:
            w = D[c].values
            w = (w - np.mean(w)) / np.std(w)
            A = np.column_stack([A, w])

    def proj(z):
        return z - A @ np.linalg.lstsq(A, z, rcond=None)[0]

    x = proj(x)
    y = proj(y)
    if x @ x < 1e-5:
        return np.nan, np.nan
    return -y @ x / (x @ x), -y @ x / np.sqrt((x @ x) * (y @ y))


def main():
    B = load()
    F, S, C = load_images(B)
    D = B[B.b != "u"].copy()
    K = S.merge(D, on="id")
    out = []
    for ix, v in K.groupby("idx"):
        if (len(v) < 18) or v.night.nunique() < 4 or np.ptp(v.loss) < 0.55:
            continue
        out.append(
            [
                ix,
                len(v),
                v.night.nunique(),
                *[effect(v, metric=k)[0] for k in ["blank", "constant", "variable"]],
            ]
        )
    t = pd.DataFrame(
        out, columns=["idx", "n", "blocks", "empty", "constant", "planted"]
    )
    t.to_csv("controls.csv", index=False, float_format="%.9g")
    print("injection", len(K), len(t), t.describe())
    m = F.pivot(index="id", columns="idx", values="counts").loc[D.id]
    A = m.iloc[:, 1:]
    # Differential within-band normalization. Only use stars observed on both sides of phase 0.44.
    h = A.groupby(D.set_index("id").band).transform("median")
    ratio = A / h
    norm = ratio.median(axis=1)
    D["primary_flux"] = m[0].values / norm.values
    D["light"] = D.primary_flux / D.groupby("band").primary_flux.transform("median")
    D["faint"] = D.light * D.contrast
    D["logpeak"] = np.log(D.peak)
    D["noise_ratio"] = D.noise / D.peak
    D.to_csv("curves.csv", index=False, float_format="%.10g")
    print("Ref differences", D.light.describe())
    rows = []
    for name, G in [
        ("griz", D),
        ("gr", D[D.b.isin(["g", "r"])]),
        ("all", B),
        ("parity0", D[D.parity == 0]),
        ("parity1", D[D.parity == 1]),
    ]:
        for definition, blocks, cov in [
            ("band", ["band"], []),
            ("night", ["band", "night"], []),
            (
                "adjusted",
                ["band"],
                ["width", "rms", "scatter", "logpeak", "noise_ratio", "mae"],
            ),
            (
                "both",
                ["band", "night"],
                ["width", "rms", "scatter", "logpeak", "noise_ratio", "mae"],
            ),
        ]:
            if cov and "logpeak" not in G:
                continue
            for metric in ["contrast", "ap", "light", "faint", "control"]:
                if metric not in G:
                    continue
                x, r = effect(G, metric=metric, blocks=blocks, cov=cov)
                rows.append([name, definition, metric, len(G), x, r])
    L = pd.DataFrame(rows, columns=["sel", "terms", "metric", "n", "loss", "corr"])
    print(
        L[(L.sel == "griz") | ((L.metric == "contrast") & (L.terms == "band"))]
        .round(6)
        .to_string(index=False)
    )
    L.to_csv("robust.csv", index=False, float_format="%.9g")
    values = []
    for a in range(48):
        d = D.copy()
        d["coef"] = C[d.index, a]
        values.append(
            [
                a * 7.5,
                *effect(d, metric="coef"),
                *effect(d, metric="coef", blocks=["band", "night"]),
            ]
        )
    L = pd.DataFrame(values, columns=["angle", "loss", "r", "loss_night", "r_night"])
    print(L.nlargest(5, "loss"))
    L.to_csv("angles.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    main()
