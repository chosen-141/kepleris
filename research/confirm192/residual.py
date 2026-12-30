"""Sensitivity to TESS baselines and aperture choices. Predictive residuals in Kepler short cadence."""

from timing import *
import sys


def sc_tests(x):
    a = x[x["mode"] == "slc"].copy()
    b = x[x["mode"] == "llc"]
    t = a.t.values
    lt = b.t.values
    left = lt.searchsorted(t).clip(1, len(lt) - 1)
    dist = np.minimum(np.abs(t - lt[left]), np.abs(t - lt[left - 1]))
    # More than half of LC and SC exposure apart. Omitted cores can still share baseline errors.
    a["independent"] = dist > 0.52 * np.median(b.step)
    out = []
    for k, (p, e, h, d) in clocks.items():
        z = a[allow(t, k)]
        for q, m in z.groupby("group"):
            m = m.sort_values("t")
            y = m[["y", "a"]].values
            step = np.median(m.step)
            ts = m.t.values
            sigma = np.median(m.sigma)
            missing = m.independent.values
            ns = np.unique(np.rint((ts - e) / p).astype(int))
            for n in ns:
                center = e + n * p
                lo, hi = np.searchsorted(ts, [center - 1.75 * h, center + 1.75 * h])
                dt = ts[lo:hi] - center
                if min(np.sum(dt < -0.75 * h), np.sum(dt > 0.75 * h)) < 0.25 * h / step:
                    continue
                template = pulse(dt, h, step)
                for part, mask in [
                    ("shared", ~missing[lo:hi]),
                    ("outside", missing[lo:hi]),
                    ("all", np.ones(len(dt), bool)),
                ]:
                    tr = template * mask
                    if tr @ tr < 3:
                        continue
                    w = coeff(dt / h, tr)
                    primary, alt = w @ y[lo:hi]
                    out.append(
                        dict(
                            signal=k,
                            subset=part,
                            q=q,
                            orbit=n,
                            n=(tr > 0).sum(),
                            depth=primary,
                            alt=alt,
                            se=sigma * np.linalg.norm(w),
                        )
                    )
    table = pd.DataFrame(out)
    table.to_csv(D / "sc_events.csv", index=False, float_format="%.9g")
    summary = []
    for (k, part), z in table.groupby(["signal", "subset"]):
        w = z.se**-2
        summary.append(
            dict(
                signal=k,
                subset=part,
                events=len(z),
                n=z.n.sum(),
                depth=np.average(z.depth, weights=w),
                alt=np.average(z.alt, weights=w),
                white_se=w.sum() ** -0.5,
            )
        )
    pd.DataFrame(summary).to_csv(
        D / "sc_residual.csv", index=False, float_format="%.9g"
    )


def one_event(seg, center, h, side, order):
    m, q, t, v, sig, step = seg
    lo, hi = t.searchsorted([center - side * h, center + side * h])
    dt = t[lo:hi] - center
    x = dt / h
    flank = np.abs(x) > 0.75
    if (np.abs(x) < 0.5).sum() < 0.4 * h / step:
        return
    if min(np.sum(x < -0.75), np.sum(x > 0.75)) < max(2, 0.25 * h / step):
        return
    pulse0 = pulse(dt, h, step)
    z = np.vander(x, order + 1)
    weights = pulse0 / (pulse0 @ pulse0)
    proj = z[flank]
    trend = np.linalg.solve(proj.T @ proj, z.T @ weights)
    weights = -weights
    weights[flank] += proj @ trend
    return (weights @ v[lo:hi]), np.linalg.norm(weights) * sig


def tess_tests(x):
    preferred = datasets(x)["preferred"]
    events = pd.read_csv(D / "fixed_events.csv")
    parts = []
    sensitivity = []
    for k, (p, e, h, d) in clocks.items():
        rows = events[(events.target == k) & events.keep]
        for side, order in [(1.75, 1), (2.5, 1), (2.5, 2), (3.5, 2), (3.5, 3)]:
            result = []
            for (mode, q), u in preferred.groupby(["mode", "group"]):
                seg = segment(mode, q, u, k)
                for r in rows[(rows["mode"] == mode) & (rows.q == q)].itertuples():
                    obs = one_event(seg, e + r.orbit * p, h, side, order)
                    if obs is None:
                        continue
                    (d1, d2), err = obs
                    result.append((q, d1, d2, err))
            if len(result) < 2:
                continue
            v = np.array(result)
            w = v[:, 3] ** -2

            def fit(omit=-1):
                keep = v[:, 0] != omit
                return np.average(v[keep, 1:3], weights=w[keep], axis=0)

            depth, alt = fit()
            leave = []
            for q in np.unique(v[:, 0]):
                r, a = fit(q)
                leave.append(r)
                if side == 1.75:
                    parts.append(
                        dict(
                            signal=k,
                            omit=int(q),
                            n=(v[:, 0] != q).sum(),
                            depth=r,
                            alt=a,
                        )
                    )
            sensitivity.append(
                dict(
                    signal=k,
                    side=side,
                    order=order,
                    n=len(result),
                    depth=depth,
                    alt=alt,
                    se=w.sum() ** -0.5,
                    min_loo=min(leave),
                    max_loo=max(leave),
                )
            )
    for name, t in [("tess_loo", parts), ("tess_model", sensitivity)]:
        pd.DataFrame(t).to_csv(D / (name + ".csv"), index=False, float_format="%.9g")


if __name__ == "__main__":
    x = pd.read_pickle(C / "photometry.pkl")
    sc_tests(x)
    tess_tests(x)
