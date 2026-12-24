"""Use Q1 positions/frequencies as-is, then test the five specific source hypotheses."""

from astrometry import *
from ephemeris import cases


def chunks(t, y, f, span):
    j = np.floor((t - t.min()) / span).astype(int)
    z = np.exp((-2j * np.pi * f) * t) * y
    return np.bincount(j, z.real) + 1j * np.bincount(j, z.imag)


def testnull(t, y, f, rng):
    # Conditional on stationarity under independent sign reversals of contiguous blocks.
    # Test the modulus, with no holdout frequency or phase optimization.
    out = []
    for span in [1, 3]:
        pieces = chunks(t, y, f, span)
        obs = abs(pieces.sum())
        m = 0
        for _ in range(10):
            flips = rng.integers(0, 2, size=(10000, len(pieces)), dtype="i1") * 2 - 1
            m += np.count_nonzero(np.abs(flips @ pieces) >= obs * (1 - 1.0e-12))
        out.append(int(m))
    return out


def centers(C, ref, f, beta):
    t, A, X, Y, good = C
    # Simultaneous regression on four harmonics, with explicitly local baselines.
    n = len(t)
    arg = 2 * np.pi * np.outer(t, np.arange(1, 5) * f)
    H = np.column_stack([np.cos(arg), np.sin(arg), np.ones(n), t - t.mean()])
    D = np.column_stack([A.reshape(n, -1), ref])
    rows = []
    for k, idx in enumerate(
        [np.arange(n)]
        + [np.r_[0 : r.min(), r.max() + 1 : n] for r in np.array_split(np.arange(n), 8)]
    ):
        coeff = np.linalg.lstsq(H[idx], D[idx], rcond=None)[0]
        for m in range(4):
            z = coeff[m] + 1j * coeff[m + 4]
            proj = (z[:-1] * np.conj(z[-1]) / abs(z[-1])).real.reshape(X.shape)
            x, y, w, e = psf(X, Y, proj, good)
            a, b = (plate(x, y) @ beta)[0]
            rows.append([k, m + 1, a, b, abs(z[-1]), w, e])
    R = pd.DataFrame(
        rows, columns=["omit", "k", "E", "N", "amplitude", "width", "shape_error"]
    )
    T = R[R.omit == 0].copy()
    jack = R[R.omit != 0].groupby("k")
    T["jack_r"] = np.sqrt(7 * (jack.E.var(ddof=0) + jack.N.var(ddof=0))).values
    return T


def go():
    rng = np.random.default_rng(76015)
    S = pd.read_csv(root / "6791freeze.csv", dtype={"source_id": str})
    L = pd.read_csv("literature6791.csv", dtype={"paper_gaia": str}).set_index("label")
    E = pd.read_csv("frequencies.csv").query("k==2").set_index("label")
    G = pd.read_csv("gaia.csv", dtype={"source_id": str}).set_index("source_id")
    rows = []
    profiles = []
    probes = []
    for q in [1, 2, 3, 4, 13]:
        M, beta, _ = getM(q)
        for p in S.itertuples():
            if p.label not in E.index:
                continue
            x, y = central(M, beta, p.ra, p.dec)
            if not np.isfinite(x):
                continue
            c = M.cut(x, y)
            t = c[0]
            yy = phot(c, x, y)
            # Primary test, fixed on Q1.
            f = p.f
            H = fixed(M, x, y, f, beta)
            e1, e3 = testnull(t, yy, f, rng) if q != 1 else (-1, -1)
            Z = abs(np.exp((-2j * np.pi * f) * t) @ yy) * (2 / len(t))
            # Independent checks of the detector response to the four harmonics.
            f0 = E.loc[p.label].f_ref
            r = centers(c, yy, f0, beta)
            r["q"] = q
            r["label"] = p.label
            yr = 2009 + ((t.mean() + 1) / 365.25) - 2016
            for name, s in [("near", p.source_id), ("pub", L.loc[p.label].paper_gaia)]:
                g = G.loc[s]
                z = (
                    sky_to_xy(g.ra, g.dec)[0]
                    + yr * np.nan_to_num([g.pmra, g.pmdec]) / 1000
                )
                r["d_" + name] = np.hypot(r.E - z[0], r.N - z[1])
                H["sep_" + name] = np.linalg.norm(sky_to_xy(H["ra"], H["dec"])[0] - z)
            i = r.iloc[1]
            rows.append(
                dict(
                    label=p.label,
                    q=q,
                    channel=int(np.load(next(iter(M.tiles.values()))[-1])["info"][2]),
                    n=len(t),
                    start=t[0],
                    end=t[-1],
                    x=x,
                    y=y,
                    covered=int(c[4].sum()),
                    f_q1=f,
                    amp=Z,
                    null_1d=e1,
                    null_3d=e3,
                    sep_near=H["sep_near"],
                    sep_pub=H["sep_pub"],
                    shape=H["shape_error"],
                    jack_r=i.jack_r,
                    east=i.E,
                    north=i.N,
                )
            )
            profiles.append(r)
            # Local diagnostic against projections of the same wave in surrounding pixels.
            Z = image(t, c[1], f, yy)
            r2 = (c[2] - x) ** 2 + (c[3] - y) ** 2
            probes.append(
                [
                    p.label,
                    q,
                    Z[r2 < 3].max(),
                    np.median(abs(Z[(r2 >= 9) & c[4]])),
                    np.max(abs(Z[(r2 >= 9) & c[4]])),
                ]
            )
            np.savez(
                root / f"{p.label}_{q}.npz",
                wave=Z,
                t=t,
                y=yy,
                X=c[2],
                Y=c[3],
                good=c[4],
                beta=beta,
            )
        M.data.cache_clear()
    T = pd.DataFrame(rows)
    T.to_csv("validation.csv", index=False, float_format="%.8f")
    pd.concat(profiles).to_csv("harmonics.csv", index=False, float_format="%.8f")
    pd.DataFrame(
        probes, columns=["label", "q", "core", "median_outer", "max_outer"]
    ).to_csv("wings.csv", index=False, float_format="%.6f")


if __name__ == "__main__":
    go()
