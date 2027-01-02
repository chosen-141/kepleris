"""Use comparison binaries and run recovery tests at the V sampling times."""

from validate import *


def controls(d):
    pool = sample()
    pool = pool[~pool.index.isin(d.name) & (pool.note == "") & ~pool.jur].copy()
    rows = []
    used = set()
    for r in d.itertuples(index=False):
        pop = pool[pool.index.str.startswith(r.name[:8])].copy()
        depth = (pop.p0 + pop.p1 + pop.s0 + pop.s1) / 4
        star = sample_single.loc[r.name]
        cost = (
            ((pop.I - r.I) / 0.65) ** 2
            + (np.log(pop.P / r.P) / 0.55) ** 2
            + (np.log(pop.n / r.n) / 0.65) ** 2
            + ((depth - (star.p0 + star.p1 + star.s0 + star.s1) / 4) / 0.08) ** 2
            + 2 * (pop.field.str[:6] != r.field[:6])
        )
        count = 0
        for name in cost.sort_values().index:
            if name in used:
                continue
            a = pop.loc[name]
            t, p, f, s = phot(a, "4I")
            h = shape(p, f, s, [a.a, a.c, 0.038, 0.038])
            v, pv, fv, sv = phot(a, "4V")
            if len(v) < 28:
                continue
            x, D = basis(pv, v, h)
            result = regress(x, D @ np.array([r.dd1, r.dd2]), fv, v, 1999)
            rows.append([r.name, name, cost[name], len(v), *result])
            used.add(name)
            count += 1
            if count == 10:
                break
    pd.DataFrame(
        rows,
        columns="target control cost n scale error z pNight leverage share".split(),
    ).to_csv("control.csv", index=False, float_format="%.6g")


def experiment(r):
    rng = np.random.default_rng(3408 + int(r.name[-5:]))
    t, p, f, s = phot(info(r), "4V")
    h = np.array([r.ph1, r.ph2, r.width, r.width2])
    X, D = basis(p, t, h)
    g = D @ np.array([r.dd1, r.dd2])
    x = design(p, h)
    b = fit(p, f, s, h)[0]
    a = np.linalg.pinv(X)
    u = g - X @ (a @ g)
    u = u / (u @ g)
    leverage = (X * a.T).sum(1) + u * u / (u @ u)
    days, idx = np.unique(np.floor(t), return_inverse=True)
    W = np.eye(len(days))[idx]
    trend = (t - 7800) / 4500
    m = x @ b
    # fixed synthetic shifts across the baseline with constant intrinsic depths
    shifted = design(p - 0.30 * min(h[2:]) * trend, h) @ b
    # use observed residuals, keeping same-night signs together
    resid = f - X @ (a @ f) - g * (u @ f)
    resid -= X @ (a @ resid)
    noise = (rng.integers(0, 2, (len(days), 512)) * 2 - 1)[idx] * resid[:, None]
    out = []
    for label, mu in [
        ("static", m),
        ("shift", shifted),
        ("injected", m + g),
        ("strong", m + 2 * g),
    ]:
        y = mu[:, None] + noise
        k = u @ y
        z = y - g[:, None] * k
        e = (z - X @ (a @ z)) / np.maximum(1 - leverage[:, None], 0.03)
        err = np.linalg.norm(W.T @ (u[:, None] * e), axis=0)
        out.append([r.name, label, len(k), np.median(k), np.sum(k > 3 * err)])
    return out


if __name__ == "__main__":
    d = pd.read_csv("targets.csv")
    sim = [j for r in d.itertuples(index=False) for j in experiment(r)]
    pd.DataFrame(sim, columns="name case trials medianScale zAbove3".split()).to_csv(
        "simulation.csv", index=False, float_format="%.7g"
    )
    sample_single = sample()
    controls(d)
