"""Compare independent Gaia astrometric predictions with the two Kepler timing streams."""

import numpy as np, pandas as pd
from gaia_orbit import sky, geometry, regress, shape, fit, C, target
from scipy.optimize import least_squares


def samples(D):
    t, z, p, s, e = D.T
    return t, np.column_stack([z, p, s, (p + s) / 2, (p - s) / 2])


def read(k):
    return np.load(C / f"b{k}.npy")


def save(file, rows):
    pd.DataFrame(rows).to_csv(file + ".csv", index=False, float_format="%.12g")


def held(t, y, g, pred):
    early = t < 56010
    L = np.column_stack([np.ones(len(t)), (t - 55500) / 365.25])
    H = np.column_stack([L, g])
    c = fit(H[early], y[early])
    y0 = L @ fit(L[early], y[early])
    y1 = H @ c
    # Choose only the line-of-sight sign from early measurements.
    term = g * pred * np.sign(c[-1])
    y2 = term + L @ fit(L[early], (y - term)[early])
    return [np.mean((y[~early] - m[~early]) ** 2) ** 0.5 for m in [y0, y1, y2]]


def one(k, o):
    D = read(k)
    t, Y = samples(D)
    g = shape(t, o)
    a, i, cs = geometry(o)
    pred = 499.005 * a / o.parallax * np.sin(i)
    out = dict(
        kic=k,
        source_id=str(o.source_id),
        n=len(t),
        period=o.period,
        e=o.eccentricity,
        inc=np.degrees(i),
        axis_mas=a,
        projected_s=pred,
    )
    A, R, res, Y0, h = regress(t, Y, g)
    for j, label in enumerate(["whole", "primary", "secondary", "common", "diff"]):
        out["r_" + label] = R[j]
        out["coeff_" + label] = A[j]
    for p, b in [("early", t < 56010), ("late", t >= 56010)]:
        if b.sum() < 3:
            continue
        out["coeff_" + p] = regress(t[b], Y[b], g[b])[0][3]
    out.update(
        zip(
            ["late_rms_line", "late_rms_model", "late_rms_photocenter"],
            held(t, Y[:, 3], g, pred),
        )
    )
    if k == target:
        save(
            "weekly",
            dict(
                bjd_minus_2400000=t,
                whole=Y[:, 0],
                primary=Y[:, 1],
                secondary=Y[:, 2],
                average=Y[:, 3],
                differential=Y[:, 4],
                gaia=g,
                adjusted=Y0[:, 3],
                light_time=A[3] * h,
                residual=res[:, 3],
            ),
        )
        print("target", out)
        print("whole held", held(t, Y[:, 0], g, pred))
    return out


def opposite(t, Y, g):
    rows = []
    for order in [1, 2, 3]:
        for group, mask in [("all", t > 0), ("early", t < 56010), ("late", t >= 56010)]:
            v = regress(t[mask], Y[mask], g[mask], order)
            for j, name in enumerate(
                ["whole", "primary", "secondary", "common", "differential"]
            ):
                rows.append(
                    dict(
                        order=order,
                        part=group,
                        channel=name,
                        n=int(mask.sum()),
                        coefficient=v[0][j],
                        correlation=v[1][j],
                        rms0=np.std(v[3][:, j]),
                        rms1=np.std(v[2][:, j]),
                    )
                )
    return rows


def timing_only(t, y, seed=None):
    # Independent Keplerian light-delay shape fit. Anchor epoch near middle of time range.
    u = t - 55650.0

    def predict(p):
        P, e, d, b, c, a, v = p
        M = (u - d) * (2 * np.pi / P)
        E = M
        for _ in range(12):
            E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        return a + v * u / 365 + b * (np.cos(E) - e) + c * np.sqrt(1 - e**2) * np.sin(E)

    if seed is None:
        starts = [
            [495, 0.35, d, b, 0, y.mean(), 0]
            for d in np.arange(-200, 210, 100)
            for b in [-100, 100]
        ]
    else:
        starts = [seed]

    def loss(q):
        return predict(q) - y

    results = [
        least_squares(
            loss,
            p,
            bounds=(
                [340, 0, -700, -1000, -1000, -4000, -5000],
                [710, 0.85, 700, 1000, 1000, 4000, 5000],
            ),
            x_scale="jac",
        )
        for p in starts
    ]
    opt = min(results, key=lambda z: z.cost)
    return opt.x, np.std(opt.fun)


def blind(D):
    t, y = samples(D)
    rows = []
    for j, name in [(3, "common"), (0, "whole")]:
        z = y[:, j]
        sol, rms = timing_only(t, z)

        def fmt(q):
            P, e, d, b, c, a, v = q
            return [P, e, 55650 + d, np.hypot(b, c), b, c]

        C = fmt(sol)
        print(name, C, "RMS", rms)
        for step in [70, 120, 200]:
            block = np.floor((t - 54950) / step)
            estimates = []
            for k in np.unique(block):
                m = block != k
                u = timing_only(t[m], z[m], sol)[0]
                u[2] -= np.rint((u[2] - sol[2]) / u[0]) * u[0]
                estimates.append(fmt(u))
            err = np.std(estimates, axis=0) * np.sqrt(len(estimates) - 1)
            print("jk", step, err)
            for q, val, s in zip(
                [
                    "period_d",
                    "eccentricity",
                    "periastron_bjd_minus_2400000",
                    "scale_s",
                    "cos_s",
                    "sin_s",
                ],
                C,
                err,
            ):
                rows.append(
                    dict(
                        channel=name,
                        block_d=step,
                        parameter=q,
                        estimate=val,
                        jackknife=s,
                        rms_s=rms,
                    )
                )
    save("timing_fit", rows)


def controls():
    study = pd.read_csv(C / "study.csv", index_col=0)
    assert len(study) == 1274 and study.n.sum() == 7804813
    O = sky()
    print(study.loc[O.index, ["prior", "weeks", "P3", "per", "train_r2", "test_gain"]])
    R = [one(k, o) for k, o in O.iterrows()]
    save("comparisons", R)
    # Evaluate the same Gaia model on the timing streams of other stars.
    pool = study[study.weeks.notna()].copy()
    rows = []
    for k in pool.index:
        t, Y = samples(read(k))
        for j, o in O.iterrows():
            g = shape(t, o)
            A, r, *_ = regress(t, Y, g)
            rows.append(
                dict(
                    kic=k,
                    orbit=j,
                    prior=bool(study.loc[k, "prior"]),
                    r_common=r[3],
                    r_diff=r[4],
                    r_whole=r[0],
                    amplitude=A[3],
                )
            )
    F = pd.DataFrame(rows)
    print("prior/other controls")
    ranks = []
    for j, z in F.groupby("orbit"):
        for metric in ["r_common", "r_whole", "r_diff"]:
            x = abs(z.loc[z.kic == j, metric].iloc[0])
            for name, b in [
                ("all", z.kic != j),
                ("unlisted", (z.kic != j) & ~z.prior),
                (
                    "similar",
                    (z.kic != j)
                    & z.kic.isin(
                        pool.index[pool.Per.between(0.22, 0.45) & (pool.weeks > 160)]
                    ),
                ),
            ]:
                ranks.append(
                    dict(
                        orbit=j,
                        subset=name,
                        channel=metric,
                        n=b.sum(),
                        as_high=(abs(z.loc[b, metric]) >= x).sum(),
                        target_abs_r=x,
                        best_other=abs(z.loc[b, metric]).max(),
                    )
                )
    Z = pd.DataFrame(ranks)
    print(Z[Z.orbit == target].to_string(index=False))
    save("ranks", Z)
    g = F[F.orbit == target].set_index("kic")
    L = study[["n", "weeks", "prior", "per", "train_r2", "test_gain"]].join(
        g[["r_common", "r_diff", "r_whole"]]
    )
    L.to_csv("screen.csv", float_format="%.5g", index_label="KIC")
    # Whole timing period benchmark.
    b = pool[pool.P3.between(28, 650)]
    print("recovered", len(b), sum(abs(b.per / b.P3 - 1) < 0.1))
    print(
        "matches with positive gains",
        sum((abs(b.per / b.P3 - 1) < 0.1) & (b.test_gain > 0)),
    )
    D = read(target)
    t, Y = samples(D)
    save("sensitivity", opposite(t, Y, shape(t, O.loc[target])))
    blind(D)


if __name__ == "__main__":
    controls()
