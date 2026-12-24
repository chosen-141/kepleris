"""KIC 2437884 event-level and blocked tests on the unfiltered IRIS time series."""

from pathlib import Path

from scipy.optimize import least_squares
import numpy as np, pandas as pd
from astropy.io import fits
from download import root

P0 = 3.306417
T0 = 132.4067


def raw():
    a = fits.getdata(root / "iris2437884.fits")
    good = np.isfinite(a["TIME"] + a["CORRECTED_FLUX"])
    return a["TIME"][good].astype(float), 1000 * a["CORRECTED_FLUX"][good].astype(float)


def group(t, y, T, P, phase=0, wide=0.24, order=1):
    c = np.rint((t - T) / P - phase).astype(int)
    x = (t - T) - (c + phase) * P
    cells = []
    for ix in np.split(np.arange(len(t)), np.where(np.diff(c) != 0)[0] + 1):
        a = ix[abs(x[ix]) < wide]
        side = a[abs(x[a]) > 0.078]
        inside = a[abs(x[a]) < 0.032]
        if len(inside) < 2 or sum(x[side] < 0) < 3 or sum(x[side] > 0) < 3:
            continue
        fit = np.polyfit(x[side], y[side], order)
        z = np.polyval(fit, x[a]) - y[a]
        cells.append(np.column_stack([c[a], x[a], z]))
    return np.vstack(cells)


def template(x, d, tau):
    # Integrated trapezoid, parameters are the full support and ingress/egress time.
    s = np.abs(x[:, None] + np.linspace(-0.5, 0.5, 13)[None, :] * 0.02043365)
    return np.clip((0.5 * d - s) / tau, 0, 1).mean(axis=1)


def fit(D, p0=None):
    m = abs(D[:, 1]) < 0.072
    c, x, y = D[m].T

    def fun(p):
        u, v, d, frac, s = p
        return s * template(x - u - (c - 220) * v, d, frac * d) - y

    if p0 is None:
        p0 = [0, 0, 0.092, 0.39, 3.0]
    return least_squares(
        fun,
        p0,
        bounds=([-0.04, -0.00012, 0.045, 0.02, 0.2], [0.04, 0.00012, 0.15, 0.50, 9]),
        loss="soft_l1",
        f_scale=1.5,
        x_scale=[0.005, 0.00001, 0.02, 0.1, 0.6],
        max_nfev=60,
    ).x


def stats(D, d, tau):
    c, x, y = D.T
    z = template(x, d, tau)
    offset = int(c.min())
    c = c - offset
    L = np.bincount(c.astype(int), weights=z * z)
    j = np.flatnonzero(L > 0.7)
    return pd.DataFrame(
        dict(c=j + offset, depth=np.bincount(c.astype(int), weights=z * y)[j] / L[j])
    )


def summary(F):
    x = F.depth.to_numpy()
    n = len(x)
    mu = x.mean()
    # Delete runs of 12 consecutive cycles. Precision for the event ensemble, not photometric systematics.
    block = F.c.to_numpy() // 12
    A = np.array([x[block != b].mean() for b in np.unique(block)])
    se = A.std() * np.sqrt(len(A) - 1)
    return [n, mu, se, mu / se, np.median(x), np.mean(x > 0)]


def main():
    t, y = raw()
    D = group(t, y, T0, P0)
    sol = fit(D)
    u, v, d, r, s = sol
    P = P0 + v
    T = T0 + u - 220 * v
    p = np.floor(D[:, 0] / 27).astype(int)
    fits1 = np.array([fit(D[p != k], sol) for k in np.unique(p)])

    def derived(Z):
        u, v, d, r, s = Z.T
        return np.array(
            [T0 + u - 220 * v, P0 + v, d * 24, d * r * 24, d * (1 - r) * 24, s]
        )

    est = derived(sol)
    err = derived(fits1).std(1) * np.sqrt(len(fits1) - 1)
    pd.DataFrame(
        dict(
            parameter=[
                "epoch_bkjd",
                "period_d",
                "support_h",
                "ingress_h",
                "fwhm_h",
                "peak_scaled",
            ],
            value=est,
            jackknife=err,
        )
    ).to_csv("transit_fit.csv", index=False, float_format="%.11g")
    print("fit", est, err, flush=True)
    rows = []
    bins = []
    events = []
    for name, wide, order in [
        ("line", 0.24, 1),
        ("narrow", 0.17, 1),
        ("quadratic", 0.34, 2),
    ]:
        for phase in [0, 0.5]:
            Q = group(t, y, T, P, phase, wide, order)
            F = stats(Q, d, d * r)
            F["phase"] = phase
            for which, keep in [
                ("all", F.c >= 0),
                ("year1", F.c < 110),
                ("later", F.c >= 110),
                ("even", F.c % 2 == 0),
                ("odd", F.c % 2 == 1),
            ]:
                rows.append([name, phase, which, *summary(F[keep])])
            if name == "line":
                events.append(F)
                for center in np.arange(-12, 13) * 0.01:
                    z = Q[abs(Q[:, 1] - center) < 0.005, 2]
                    bins.append(
                        [
                            phase,
                            center,
                            len(z),
                            np.mean(z),
                            np.median(z),
                            np.std(z) / np.sqrt(len(z)),
                        ]
                    )
    R = pd.DataFrame(
        rows,
        columns=[
            "baseline",
            "phase",
            "subset",
            "n",
            "depth_scaled",
            "se",
            "ratio",
            "median",
            "positive",
        ],
    )
    R.to_csv("transit_tests.csv", index=False, float_format="%.8g")
    pd.DataFrame(bins, columns=["phase", "dt", "n", "mean", "median", "se"]).to_csv(
        "transit_profile.csv", index=False, float_format="%.9g"
    )
    E = pd.concat(events)
    E.to_csv("transit_events.csv", index=False, float_format="%.8g")
    print(R[R.subset == "all"].to_string(index=False), flush=True)
    rng = np.random.default_rng(38125)
    F = E[E.phase == 0.5]
    values = np.bincount(F.c // 12, weights=F.depth)
    trials = (
        rng.integers(0, 2, size=(100000, len(values)), dtype="i1") * 2 - 1
    ) @ values
    print("block signed", sum(trials >= values.sum() - 1.0e-8), flush=True)
    C = []
    for ph in np.arange(30, 371) / 400:
        z = stats(group(t, y, T, P, ph), d, d * r)
        C.append([ph, *summary(z)])
    C = pd.DataFrame(
        C, columns=["phase", "n", "depth_scaled", "se", "ratio", "median", "positive"]
    )
    C.to_csv("transit_scan.csv", index=False, float_format="%.7g")
    print(C.nlargest(5, "ratio").to_string(index=False))


if __name__ == "__main__":
    main()
