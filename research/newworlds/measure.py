"""Finite-integration fits to local transit windows, both missions."""

from screen import *
from scipy.optimize import least_squares

inv = pd.read_csv("inventory.csv")
targets = pd.read_csv("targets.csv").set_index("KOI")
tim = pd.read_csv(V / "hol.csv")


def events(k, mission="K", lag=0, window=1.9, custom=None):
    r = targets.loc[k]
    z = tim[(tim.KOI == k) & (tim.Out == 0) & (tim.Over == 0)]
    if k == 13.01:
        t0 = r.koi_time0bk + (np.arange(-10, 3300) + lag) * r.koi_period
    elif custom is not None:
        t0 = custom
    else:
        t0 = z.time.to_numpy() + z["O-C"].to_numpy() / 1440
    out = []
    for a in inv[(inv.kic == r.kepid) & (inv.mission == mission)].itertuples():
        u = np.load(V / (a.key + ".npy"))
        for t in t0[(t0 >= a.start) & (t0 <= a.stop)]:
            x = (u[:, 0] - t) * 24 / r.koi_duration
            ok = abs(x) < window
            if (
                (abs(x) < 0.5).sum() < 0.72 * r.koi_duration / (a.dt * 24)
                or (ok & (x > 0.7)).sum()
                < 0.52 * (window - 0.7) * r.koi_duration / (a.dt * 24)
                or (ok & (x < -0.7)).sum()
                < 0.52 * (window - 0.7) * r.koi_duration / (a.dt * 24)
            ):
                continue
            out.append(
                (a.segment, t, x[ok], u[ok, 1:], a.dt * 24 / r.koi_duration, a.noise)
            )
    return out


def ramp(x, d):
    z = np.clip(x + d / 2, 0, d)
    return (z / d) * (x + d / 2 - z / 2)


def shape(x, d, p):
    h, w, a, b, c = p
    x = abs(x - h)
    v = (w + a) / 2 - x
    # integral of a unit-height trapezoid, then smooth center-to-limb weight
    return b * (ramp(v, d) - ramp(v - a, d)) / a * (1 - c * (2 * x / w) ** 2)


def pack(E):
    m = np.cumsum([0] + [len(e[2]) for e in E])
    x = np.hstack([e[2] for e in E])
    y = np.vstack([e[3] for e in E])
    d = np.repeat([e[4] for e in E], np.diff(m))
    return x, y, d, m


def fitshape(E, k, flux=1, degree=2, fix=None, eclipse=False, detail=False, noise=None):
    x, Y, d, m = pack(E)
    z = Y[:, flux]
    r = targets.loc[k]
    depth = r.koi_depth if not eclipse else 110
    group = np.repeat(np.arange(len(E)), np.diff(m))
    sig = np.array([e[5] for e in E])[group] if noise is None else noise
    A = np.column_stack([x**i for i in range(degree + 1)])

    def sums(g):
        return np.add.reduceat(g, m[:-1], axis=0)

    G = np.linalg.inv(sums(A[:, :, None] * A[:, None, :]))

    def proj(y):
        return y - np.sum(
            A * np.einsum("kij,kj->ki", G, sums(A * y[:, None]))[group], axis=1
        )

    start = np.array([0.0, 0.90, 0.115, depth, 0.13])
    lo = [-0.21, 0.54, 0.016, 0.0, -0.25]
    hi = [0.21, 1.35, 0.38, 4 * depth, 0.53]
    free = [0, 1, 2, 3, 4]
    if eclipse:
        free.remove(4)
        start[4] = 0.0
    if fix is not None:
        free = [0, 1, 3]
        start[2], start[4] = fix

    def f(p):
        start[free] = p
        return proj(z - shape(x, d, start)) / sig

    sol = least_squares(
        f,
        start[free],
        bounds=(np.array(lo)[free], np.array(hi)[free]),
        loss="soft_l1",
        f_scale=3,
        x_scale="jac",
        max_nfev=80,
    )
    res = f(sol.x)
    s = 1.4826 * np.median(abs(res - np.median(res)))
    cov = np.linalg.pinv(sol.jac.T @ sol.jac) * max(0.6, s) ** 2
    err = np.zeros(5)
    err[free] = np.sqrt(abs(np.diag(cov)))
    if detail:
        return start, err, res, x, Y, d, m
    D = r.koi_duration * 60
    return dict(
        koi=k,
        segment=E[0][0],
        t=np.mean([e[1] for e in E]),
        events=len(E),
        points=len(x),
        shift=start[0] * D,
        eshift=err[0] * D,
        width=start[1] * D,
        ewidth=err[1] * D,
        ramp=start[2] * D,
        eramp=err[2] * D,
        depth=start[3],
        edepth=err[3],
        curve=start[4],
        ecurve=err[4],
        scatter=s,
    )


def main():
    allrows = []
    single = []
    for k in targets.index:
        for mission in ["K", "T"] if k == 13.01 else ["K"]:
            for lag in [0, 0.5] if k == 13.01 else [0]:
                E = events(k, mission, lag)
                if not E:
                    continue
                for flux in [1, 0]:
                    meta = dict(
                        mission=mission, flux=["SAP", "PDC"][flux], eclipse=int(lag > 0)
                    )
                    r = fitshape(E, k, flux, eclipse=bool(lag))
                    print(meta, pd.Series(r).round(3).to_dict(), flush=True)
                    allrows.append({**meta, **r})
                    fix = (r["ramp"] / (60 * targets.loc[k].koi_duration), r["curve"])
                    sets = (
                        [
                            [e for e in E if e[0] == j]
                            for j in sorted(set(e[0] for e in E))
                        ]
                        if k == 13.01
                        else [[e] for e in E]
                    )
                    for collection in sets:
                        if k == 13.01 and len(collection) < 2:
                            continue
                        for variant in (
                            ["free", "fixed", "cubic"]
                            if k == 13.01 and not lag
                            else ["fixed"]
                        ):
                            a = fitshape(
                                collection,
                                k,
                                flux,
                                degree=3 if variant == "cubic" else 2,
                                fix=fix if variant == "fixed" else None,
                                eclipse=bool(lag),
                            )
                            single.append(dict(**meta, variant=variant, **a))
    pd.DataFrame(allrows).to_csv("profiles.csv", index=False, float_format="%.10g")
    z = pd.DataFrame(single)
    z[z.koi == 13.01].to_csv("k13.csv", index=False, float_format="%.10g")
    z[z.koi != 13.01].to_csv("others.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
