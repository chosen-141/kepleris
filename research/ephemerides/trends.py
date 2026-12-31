"""Extrapolate Kepler clocks. Fit constant period, quadratic, mission-offset and seasonal controls."""

from targets import *


def solve(x, y, e, s=2):
    w = 1 / e**2
    X = np.array([x**i for i in range(s + 1)]).T if np.isscalar(s) else s
    B = np.linalg.pinv((X.T * w) @ X)
    L = B @ (X.T * w)
    b = L @ y
    res = y - X @ b
    stat = np.sum((res / e) ** 2)
    nu = len(y) - len(b)
    h = (L * X.T).sum(axis=0)
    sig = np.maximum(
        np.sqrt(np.diag(B) * max(1, stat / max(nu, 1))),
        np.linalg.norm(L * (res / np.maximum(0.02, 1 - h)), axis=1),
    )
    return b, sig, res, stat, nu, L


def series(d):
    return d[d.ok & (d.depth > 8 * d.err_depth) & (d.error < 6)].sort_values("bkjd")


def estimate(r, d, variant):
    d = series(d)
    x = (d.bkjd.to_numpy() - 800) / 365.25
    y = d["shift"].to_numpy() * 60
    k = d.file.str.startswith("K").to_numpy()
    e = d.error.to_numpy() * 60
    if variant == "floor":
        e = np.hypot(e, np.where(k, 3.0, 20.0))
    if sum(k) < 8 or sum(~k) < 2 or np.ptp(x[k]) < 2.6:
        return
    b, s, res, stat, nu, L = solve(x[k], y[k], e[k], 1)
    T = x[~k]
    delta = y[~k] - b[0] - b[1] * T

    def late(j):
        if sum(j) < 1:
            return np.nan, np.nan
        mean = np.average(delta[j], weights=e[~k][j] ** -2)
        u = np.average(T[j], weights=e[~k][j] ** -2)
        err = np.sqrt(
            np.linalg.norm(([1, u] @ L) * e[k]) ** 2 * max(1, stat / nu)
            + max(1, np.sum(((delta[j] - mean) / e[~k][j]) ** 2) / max(sum(j) - 1, 1))
            / sum(e[~k][j] ** -2)
        )
        return mean, err

    off, err = late(T > 0)
    a, ae = late(T < 10.8)
    l, le = late(T >= 10.8)
    v = solve(x, y, e, 1)
    q = solve(x, y, e, 2)
    pc = 2000 * r.period / 365.25
    C = np.column_stack([np.ones(len(x)), x, x * x, 1.0 - k])
    m = solve(x, y, e, C)
    loo = []
    for i in range(len(x)):
        j = np.arange(len(x)) != i
        loo.append(solve(x[j], y[j], e[j])[0][2] * pc)
    return [
        r.kic,
        r.name,
        variant,
        sum(k),
        sum(~k),
        d.events.sum(),
        d.n.sum(),
        off,
        err,
        a,
        ae,
        l,
        le,
        pc * q[0][2],
        pc * q[1][2],
        q[0][2] / q[1][2],
        pc * m[0][2],
        pc * m[1][2],
        min(loo),
        max(loo),
        v[3],
        q[3],
        q[4],
        r.epoch + b[0] / 86400 - 800 * b[1] / 365.25 / 86400,
        r.period * (1 + b[1] / 365.25 / 86400),
    ]


def run():
    d = read_parts("timings")
    out = []
    for r in pd.read_csv("targets.csv").itertuples():
        for var in ["pdc", "linear", "sap", "floor"]:
            z = d[(d.kic == r.kic) & (d["mode"] == ("pdc" if var == "floor" else var))]
            q = estimate(r, z, var)
            if q:
                out.append(q)
    a = pd.DataFrame(
        out,
        columns="kic name variant K T events n delta_s sigma_s before_s before_err after_s after_err ms_yr se z mission_free mission_err loo_min loo_max lin_chi2 quad_chi2 dof epoch_K period_K".split(),
    )
    a.to_csv("rates.csv", index=False, float_format="%.12g")
    print(
        a[a.variant == "pdc"]
        .sort_values("z", key=abs, ascending=False)
        .iloc[:, :19]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
