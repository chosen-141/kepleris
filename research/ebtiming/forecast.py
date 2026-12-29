"""Observing design only. Differentiate the timing model to predict systemic velocity."""

from physics import orbit_samples
from gaia_orbit import ORIGIN, shape
import numpy as np, pandas as pd
from astropy.time import Time
from validate import save


def main():
    o = pd.read_csv("orbit.csv").iloc[0]
    q = pd.read_csv("weekly.csv")
    t = q.bjd_minus_2400000.to_numpy()
    y = q.average.to_numpy()
    # Perturb orbital parameters by Gaia covariance and residuals in 70 day blocks.
    draws = orbit_samples(o, 4097)
    amp = np.zeros(len(draws))
    d = ((t - 54950) // 70).astype(int)
    sign = np.random.default_rng(2008).choice([-1, 1], size=(len(draws), 1 + d.max()))
    sign[0] = 1
    ydraw = y + (sign[:, d] - 1) * q.residual.to_numpy()
    M = draws[:, [5, 7, 6, 8]].reshape(-1, 2, 2)
    U, S, V = np.linalg.svd(M)
    cs = V[:, -1, :]
    cs *= np.sign(cs @ cs[0])[:, None]
    P, tp, e = draws[:, 9:].T

    def predict(x, velocity=False):
        mean = (x[None, :] - ORIGIN - tp[:, None]) * (2 * np.pi / P[:, None])
        E = mean.copy()
        for _ in range(12):
            E -= (E - e[:, None] * np.sin(E) - mean) / (1 - e[:, None] * np.cos(E))
        if velocity:
            der = (
                -np.sin(E) * cs[:, 0, None]
                + np.sqrt(1 - e[:, None] ** 2) * np.cos(E) * cs[:, 1, None]
            )
            return (
                299792.458
                * der
                * (2 * np.pi / P[:, None])
                / 86400
                / (1 - e[:, None] * np.cos(E))
            )
        return (np.cos(E) - e[:, None]) * cs[:, 0, None] + np.sqrt(
            1 - e[:, None] ** 2
        ) * np.sin(E) * cs[:, 1, None]

    Z = predict(t)
    Q = np.linalg.qr(np.column_stack([np.ones(len(t)), t]))[0]
    h = Z - (Z @ Q) @ Q.T
    amp = (h * ydraw).sum(axis=1) / (h * h).sum(axis=1)
    # First day each month. Illustrative planning epochs in BJD(TDB), no observatory-specific offset.
    dates = [f"{year}-{m:02}-01" for year in range(2027, 2030) for m in range(1, 13)]
    epochs = Time(dates, format="iso", scale="tdb").jd - 2400000
    rv = predict(epochs, True) * amp[:, None]
    # Central derivative and amplitude must agree with the same projection used for the light delay.
    der = (shape(epochs + 0.001, o) - shape(epochs - 0.001, o)) / 0.002
    r = (
        der
        * 299792.458
        / 86400
        * pd.read_csv("comparisons.csv").query("kic==11295026").coeff_common.iloc[0]
    )
    np.testing.assert_allclose(rv[0], r, rtol=0.000001)
    out = pd.DataFrame(
        dict(
            date_tdb=dates,
            bjd_minus_2400000=epochs,
            rv_kms=rv[0],
            **{f"p{x}": np.percentile(rv[1:], x, axis=0) for x in [5, 16, 50, 84, 95]},
        )
    )
    save("forecast", out)
    # Avoid choosing unobservable winter months. Calendar dates have no observatory visibility guarantee.
    subset = out.index[np.isin(np.arange(36) % 12, np.arange(4, 10))]
    j, k = min(
        [(j, k) for j in subset for k in subset if k > j],
        key=lambda pair: -abs(np.median(rv[:, pair[1]] - rv[:, pair[0]])),
    )
    delta = rv[:, k] - rv[:, j]
    print(dates[j], dates[k], delta[0], np.percentile(delta[1:], [5, 16, 50, 84, 95]))
    rows = []
    for j, k in [(8, 16), (8, 18), (9, 16), (j, k)]:
        dr = rv[:, k] - rv[:, j]
        rows.append(
            dict(
                first=dates[j],
                second=dates[k],
                delta_kms=dr[0],
                **{f"p{i}": np.percentile(dr[1:], i) for i in [5, 16, 50, 84, 95]},
            )
        )
    save("differences", rows)
    print(pd.DataFrame(rows))


if __name__ == "__main__":
    main()
