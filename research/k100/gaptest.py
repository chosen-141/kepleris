"""Forward prediction of the Kepler-1897.02 Q2 gap shoulders from its measured Q13 transit."""

from survey import *
from scipy.special import logsumexp
from scipy.stats import qmc

e0 = 1250.105
P = 342.136
e2 = e0 - 3 * P


def setup(t, y, e, window=0.81, deg=1):
    m = abs(t - e) < window
    x = t[m] - e
    Y = 1e6 * (y[m] / np.median(y[m]) - 1)
    M = np.polynomial.polynomial.polyvander(x, deg)
    proj = np.eye(len(x)) - M @ np.linalg.pinv(M)
    i = (abs(t - e) < 12) & (abs(t - e) > 0.6)
    yy = y[i]
    sd = medstd(np.diff(yy)) / np.median(yy) * 1e6 / np.sqrt(2)
    return x, Y, proj, sd


def shape(t, dt, h, g, ld):
    u = t[None, :] - dt[:, None]
    w = (h - g)[:, None] / 24
    ing = g[:, None] / 24
    ans = np.zeros_like(u)
    for c in [-0.4, -0.2, 0, 0.2, 0.4]:
        q = abs(u + c * DT)
        ans += np.clip((0.5 * (w + ing) - q) / ing, 0, 1) * (
            1 - ld[:, None] * np.minimum(1, (2 * q / w) ** 2)
        )
    return ans / 5


def evaluate(d1, d2, U, condition=False):
    # Q13 and Q2 use separate additive polynomial trends and empirical per-quarter noise scales.
    n = len(U)
    dt, h, g, ld, dp = U.T
    allstats = []
    for i in range(0, n, 768):
        b = slice(i, i + 768)
        A = []
        for j, (t, Y, proj, sd) in enumerate([d1, d2]):
            c = dt[b] if j == 0 else dt[b] - 3 * dp[b]
            Z = shape(t, c, h[b], g[b], ld[b])
            Z0 = Z @ proj
            B = -(Z0 @ Y) / sd**2
            Q = np.sum(Z0 * Z0, axis=1) / sd**2
            A.append([B, Q, Z.sum(axis=1)])
        B, Q, _ = A[0]
        B2, Q2, E = A[1]
        best = B / Q
        v1 = 0.5 * B**2 / Q - 0.5 * np.log(Q)
        v2 = 0.5 * (B + B2) ** 2 / (Q + Q2) - 0.5 * np.log(Q + Q2)
        allstats.append(np.column_stack([v1, v2, best, E, Q2]))
    s = np.concatenate(allstats)
    n1, n2 = [logsumexp(s[:, j]) for j in [0, 1]]
    weight = np.exp(s[:, 0] - n1)
    order = np.argsort(h)
    q = np.interp([0.025, 0.5, 0.975], np.cumsum(weight[order]), h[order])
    return [
        n2 - n1,
        np.sum(weight * s[:, 2]),
        np.sum(weight * dt),
        *q,
        np.sum(weight * g),
        np.sum(weight * s[:, 3]),
        np.dot(weight, np.exp(np.minimum(0, s[:, 1] - s[:, 0]))),
        1 / (weight @ weight),
    ]


def run():
    t, s, p, q = read(4067925)
    m = np.isfinite(t + p + s) & ((q.astype(int) & ~8320) == 0)
    t, s, p = t[m], s[m], p[m]
    v = qmc.Sobol(5, scramble=True, seed=1250).random_base2(15)
    rows = []
    for label, y in [("pdc", p), ("sap", s)]:
        for window, deg in [(0.81, 1), (0.65, 1), (1.1, 2)]:
            d1 = setup(t, y, e0, window, deg)
            d2 = setup(t, y, e2, window, deg)
            for mode in ["free", "table", "shorter"]:
                bounds = {
                    "free": [7.5, 13.5],
                    "table": [11.34, 11.60],
                    "shorter": [10.37, 10.63],
                }[mode]
                U = qmc.scale(
                    v,
                    [-0.04, bounds[0], 0.5, 0.05, -0.004],
                    [0.04, bounds[1], 2.4, 0.35, 0.004],
                )
                z = evaluate(d1, d2, U)
                rows.append([label, window, deg, mode, d1[-1], d2[-1], *z])
                if label == "pdc" and window == 0.81:
                    print(rows[-1], flush=True)
    tab = pd.DataFrame(
        rows,
        columns="flux window deg mode Q13_rms Q2_rms log_ratio mean_depth offset H025 Hmed H975 ingress Q2_eq mean_clipped_ratio ess".split(),
    )
    tab.to_csv("shoulder.csv", index=False, float_format="%.9g")
    data = []
    for name, e in [("Q2", e2), ("Q13", e0)]:
        x, Y, proj, sd = setup(t, p, e)
        outside = abs(x) > 0.27
        Y0 = Y - np.polyval(np.polyfit(x[outside], Y[outside], 1), x)
        for i in range(len(x)):
            data.append([name, e + x[i], 24 * x[i], Y0[i], sd])
    pd.DataFrame(data, columns="quarter t hours residual_ppm sigma".split()).to_csv(
        "shoulder_data.csv", index=False, float_format="%.10g"
    )
    # On both aliases test the exact cadence windows against mask changes.
    rows = []
    for k in [4067925, 5005121]:
        t, s, p, q = read(k)
        e, h, _, _ = constants[k]
        for flag, m in [
            ("sap", np.isfinite(s)),
            ("pdc", np.isfinite(p)),
            ("nominal", np.isfinite(p + s) & ((q.astype(int) & ~8320) == 0)),
            ("strict", np.isfinite(p + s) & (q == 0)),
        ]:
            a = t[m & np.isfinite(t)]
            for l, r in intervals(a - e, 0.5 * (h / 24 + DT)):
                if r < 600:
                    rows.append([k, flag, l, r])
    pd.DataFrame(rows, columns=["kic", "mask", "lo", "hi"]).to_csv(
        "first_windows.csv", index=False, float_format="%.11g"
    )


if __name__ == "__main__":
    run()
