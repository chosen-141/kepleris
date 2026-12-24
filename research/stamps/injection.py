"""Spatial recovery checks using measured calibration-star profiles in the true target aperture."""

from astrometry import *


def check(M, q, H):
    C = M.cut(H.x, H.y)
    t, A, X, Y, good = C
    D = np.load(root / f"6791-42_{q}.npz")
    cal = pd.read_csv(root / f"calcheck{q}.csv", dtype={"gaia": str})
    # Use every fitted calibrator at least once. Eight off-carrier realizations per star.
    gen = np.random.default_rng(3562 + q)
    n = 8 * len(cal)
    freq = gen.uniform(3.2, 4.7, n)
    freq[abs(freq - H.f_q1) < 0.13] += 0.35
    noise = (
        (2 / len(t)) * np.exp(-2j * np.pi * np.outer(freq, t)) @ A.reshape(len(t), -1)
    )
    # Use the measured in-phase peak to scale the injected core.
    scale = D["wave"].max()
    samples = []
    for j, s in enumerate(cal.itertuples()):
        x, y = round(s.x), round(s.y)
        yy, xx = np.mgrid[y - 2 : y + 3, x - 2 : x + 3]
        shape = M.med[yy, xx]
        if not np.isfinite(shape).all():
            continue
        B = shape - np.percentile(shape, 10)
        # Carry the star's own sub-pixel phase through the test.
        B = B / B.max() * scale
        dx = xx - x
        dy = yy - y
        weights = np.exp(-0.5 * ((xx - s.x) ** 2 + (yy - s.y) ** 2) / 0.92**2)
        for k in range(8):
            h = 8 * j + k
            background = noise[h].reshape(X.shape)[2:7, 2:7]
            signal = B * np.exp(2j * np.pi * gen.random()) + background
            ph = np.sum(signal * weights)
            img = (signal * np.conj(ph) / abs(ph)).real
            a, b, w, e = psf(xx, yy, img, np.ones_like(B, dtype=bool))
            # Cross-fitted calibration residual plus displacement induced by noise and background subtraction.
            change = ((plate(a, b) - plate(s.x, s.y)) @ D["beta"])[0]
            de, dn = change + [s.cv_e, s.cv_n]
            samples.append([q, s.gaia, h, frequency_round(freq[h]), de, dn, e])
    return pd.DataFrame(
        samples, columns=["q", "gaia", "trial", "freq", "e", "n", "shape"]
    )


def frequency_round(f):
    return round(float(f), 7)


def run():
    S = pd.read_csv("validation.csv").query("label=='6791-42'")
    out = []
    for p in S.itertuples():
        M = Mosaic("6791", p.q)
        Z = check(M, p.q, p)
        M.data.cache_clear()
        out.append(Z)
        print(p.q, len(Z), flush=True)
    R = pd.concat(out)
    R["dist"] = np.hypot(R.e, R.n)
    R.to_csv(root / "inj.csv", index=False)
    summary = []
    for q, z in R.groupby("q"):
        sep = S[S.q == q].sep_near.iloc[0]
        summary.append(
            [
                q,
                len(z),
                z.gaia.nunique(),
                *np.percentile(z.dist, [50, 90, 95, 99]),
                sep,
                (z.dist >= sep).sum(),
            ]
        )
    pd.DataFrame(
        summary,
        columns=["q", "n", "stars", "q50", "q90", "q95", "q99", "observed", "as_large"],
    ).to_csv("injection.csv", index=False, float_format="%.6f")
    # More conservative comparisons use the *same* calibrator across different channels.
    R = R.query("q<5")
    J = R.groupby("gaia").q.nunique()
    direct = pd.read_csv("harmonics.csv").query('label=="6791-42" and k==2 and q<5')
    g = pd.read_csv("gaia.csv").query('label=="6791-42"').iloc[0]
    obs = direct[["E", "N"]].values - sky_to_xy(g.ra, g.dec)

    def f(x):
        return np.linalg.norm(np.median(x, axis=1), axis=1)

    observed = f(obs[None])[0]
    rng = np.random.default_rng(92125)
    trials = np.array(
        [
            z[["e", "n"]].values[rng.integers(len(z), size=100000)]
            for _, z in R.groupby("q")
        ]
    ).transpose(1, 0, 2)
    null = f(trials)
    common = (
        R[R.gaia.isin(J[J == 4].index)]
        .groupby(["gaia", "q"])[["e", "n"]]
        .median()
        .reset_index()
    )
    joint = f(common[["e", "n"]].to_numpy().reshape(-1, 4, 2))
    common.to_csv("common.csv", index=False, float_format="%.6f")
    print(
        "observed",
        observed,
        "null",
        len(null),
        sum(null >= observed),
        np.percentile(null, [95, 99, 99.9]),
        "paired",
        len(joint),
        sum(joint >= observed),
        max(joint),
        flush=True,
    )


if __name__ == "__main__":
    run()
