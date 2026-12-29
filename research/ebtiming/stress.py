"""Stress the fixed Gaia test using signal insertions, photometric surrogates and rebinning."""

from validate import read, regress, samples, fit, held, save
from gaia_orbit import target, shape, sky, C
from search import reduce
import numpy as np, pandas as pd


def stress():
    # Window-matched controls, excluding catalog matches flagged in the coarse prior screen.
    f = pd.read_csv(C / "study.csv", index_col=0)
    pool = f[(~f.prior) & f.weeks.notna() & (f.index != target)]
    scores = []
    model = sky().loc[target]
    for k in pool.index:
        t, Y = samples(read(k))
        z = Y[:, 3]
        g = shape(t, model)
        line = regress(t, z[:, None], g)
        # For each sign the observation is held fixed. Injection changes only the common mode.
        for amp in (0, 25, -25, 50, -50, 100, -100, 200, -200):
            y = z + g * amp
            a, r = regress(t, y[:, None], g)[:2]
            L, M, _ = held(t, y, g, 0)
            # Retrospective diagnostic, require high correlation AND a factor-of-two MSE improvement.
            scores.append(
                [
                    k,
                    amp,
                    a[0],
                    abs(r[0]),
                    1 - (M / L) ** 2,
                    abs(r[0]) >= 0.8 and M**2 <= 0.5 * L**2,
                ]
            )
    F = pd.DataFrame(scores, columns=["kic", "amp", "coef", "r", "gain", "detected"])
    print("positions", len(F), len(F.query("amp!=0")))
    R = []
    for a, g in F.groupby(F.amp.abs()):
        R.append(
            dict(
                inserted_s=a,
                systems=g.kic.nunique(),
                placements=len(g),
                passed=g.detected.sum(),
                fraction=g.detected.mean(),
                median_abs_r=g.r.median(),
                median_gain=g.gain.median(),
            )
        )
    save("injection", R)
    print(pd.DataFrame(R))


def ref_data():
    for f in sorted(C.glob("chunk???")):
        with f.open() as file:
            for line in file:
                if line.startswith(str(target) + "\t"):
                    for k, g in reduce(f.name):
                        if k == target:
                            return g
                    break
    raise ValueError("target not found")


def estimates():
    D = ref_data()
    g = sky().loc[target]
    R = []
    print("counts", D.groupby("type").size())
    for step in (3, 7, 14, 21, 35):
        for shift in (0, 0.5):
            s = D.groupby([np.floor((D.bjd.to_numpy() - 54950) / step - shift), "type"])
            counts = s.size().unstack()
            med = s.y.median().unstack()
            t = s.bjd.mean().unstack()[0]
            for method in ("median", "mean", "paired"):
                y = med if method != "mean" else s.y.mean().unstack()
                ok = (counts >= 2).all(axis=1) & (med.notna().all(axis=1))
                if method == "paired":
                    # Pair primary and following secondary before taking median.
                    z = D[D.type == 1]
                    q = D[D.type == 2]
                    y2 = pd.merge_asof(
                        z.sort_values("bjd"),
                        q.sort_values("bjd"),
                        on="bjd",
                        direction="forward",
                        tolerance=0.19,
                    ).dropna()
                    q = (y2.y_x + y2.y_y) / 2
                    v = (
                        q.groupby(np.floor((y2.bjd - 54950) / step - shift))
                        .median()
                        .reindex(y.index)
                    )
                    ok = ok & v.notna()
                else:
                    v = (y[1] + y[2]) / 2
                T = t[ok].values
                Z = v[ok].values
                P = shape(T, g)
                a, r = regress(T, Z[:, None], P)[:2]
                L, M, O = held(T, Z, P, 0)
                R.append(
                    dict(
                        bin_d=step,
                        shift=shift,
                        method=method,
                        n=len(T),
                        coefficient=a[0],
                        correlation=r[0],
                        late_gain=1 - (M / L) ** 2,
                    )
                )
    X = pd.DataFrame(R)
    print(X.min(numeric_only=True), X.max(numeric_only=True))
    save("rebin", R)


def contamination():
    t, Y = samples(read(target))
    g = shape(t, sky().loc[target])
    z = Y[:, 3]
    d = Y[:, 4]
    years = (t - t.mean()) / 365.25
    simple = np.column_stack([np.ones(len(t)), years])
    mats = [
        ("line", simple),
        ("spots", np.column_stack([simple, d])),
        ("spots_sq", np.column_stack([simple, d, d**2])),
    ]
    for i, p in enumerate([365.25, 372.53, 90.0, 500.1627219361]):
        w = 2 * np.pi * t / p
        mats.append(
            (f"period_{p:.1f}", np.column_stack([simple, np.sin(w), np.cos(w)]))
        )
    # Fit nuisance offsets by quarter and annually repeated roll phases.
    b = (
        pd.read_csv("../oscillations/quarters.csv")
        .query("kepid==5395645")
        .sort_values("q")
    )
    boundaries = (b["last"].to_numpy()[:-1] + b["first"].to_numpy()[1:]) / 2 + 54833
    quarters = np.searchsorted(boundaries, t)
    for key, i in [("orientation", quarters % 4), ("quarter", quarters)]:
        A = np.column_stack([simple, np.eye(max(i) + 1)[i, 1:]])
        mats.append((key, A))
        mats.append((key + "_spots", np.column_stack([A, d])))
    rows = []
    for k, A in mats:
        y0 = z - A @ fit(A, z)
        h = g - A @ fit(A, g)
        c = h @ y0 / (h @ h)
        u = y0 - c * h
        rows.append(
            dict(
                nuisance=k,
                coefficient=c,
                corr=np.corrcoef(h, y0)[0, 1],
                rms_null=np.std(y0),
                rms_model=np.std(u),
            )
        )
    save("nuisance", rows)
    print(pd.DataFrame(rows).round(3).to_string(index=False))


if __name__ == "__main__":
    contamination()
    estimates()
    stress()
