"""Search Conroy whole-orbit timings, evaluate the two eclipse streams, reserve last ~380 days."""

from fetch import C, frame, ranges
import sys
import numpy as np
import pandas as pd
import subprocess, re


def reduce(k):
    path = C / k
    with path.open() as raw:
        i = next(i for i, x in enumerate(raw) if x.startswith("KIC\t"))
    z = pd.read_csv(
        path,
        sep="\t",
        skiprows=i + 3,
        comment="#",
        header=None,
        names=["id", "bjd", "y", "err", "type"],
    )
    assert len(z) > 0
    yield from z.groupby("id")


def bins(g):
    # Whole, primary, secondary. Require multiple estimates in the same week.
    t = g.bjd.to_numpy()
    j = np.floor((t - 54950) / 7).astype(int)
    G = g.groupby([j, "type"])
    y = G.y.median().unstack().reindex(columns=[0, 1, 2])
    count = G.size().unstack().reindex(columns=y.columns)
    y = y[(count >= 2).all(axis=1) & y.notna().all(axis=1)].copy()
    if len(y) == 0:
        return np.empty((0, 5))
    mid = G.bjd.mean().unstack().iloc[:, 0].loc[y.index].values
    e = G.err.median().unstack().iloc[:, 0].loc[y.index].values
    return np.column_stack([mid, y, e])


def fit(X, y):
    return np.linalg.lstsq(X, y, rcond=None)[0]


def rss(y):
    return (y**2).sum(axis=0)


def sieve(t, y):
    H = np.column_stack([np.ones(len(t)), t, t**2])
    Q = np.linalg.qr(H)[0]
    w = np.linspace(1 / 650.0, 1 / 28.0, 500)
    A = np.exp(2j * np.pi * t[:, None] * w)
    B = A - Q @ (Q.T @ A)
    c, s = B.real.copy(), B.imag.copy()
    a, b, d = rss(c), rss(s), (c * s).sum(axis=0)
    p, q = c.T @ y, s.T @ y
    power = (p * p * b + q * q * a - 2 * d * p * q) / (a * b - d * d)
    return w[power.argmax()]


def stats(X):
    t = X[:, 0] - 55500
    y = X[:, 1:4]
    n = t < 510
    if n.sum() < 80 or (~n).sum() < 25:
        return {}
    y = y - y[n].mean(0)
    H = np.column_stack([np.ones(len(t)), t, t**2])
    L = H[:, :2]
    ll = L @ fit(L[n], y[n])
    quad = fit(H[n], y[n])
    qq = H @ quad
    qtrain = fit(H[~n], y[~n])
    qfull = fit(H, y)
    f = sieve(t[n], y[n, 0])
    W = np.column_stack([np.cos(2 * np.pi * t * f), np.sin(2 * np.pi * t * f)])
    A = np.column_stack([H, W])
    coef = fit(A[n], y[n])
    a = A @ coef
    ref = H @ coef[:3]
    signal = a - ref
    em = 1 - rss(y[n] - a[n]) / rss(y[n] - qq[n])
    gain = 1 - rss(y[~n] - a[~n]) / rss(y[~n] - ref[~n])
    qtg = 1 - rss(y[n] - qq[n]) / rss(y[n] - ll[n])
    qgain = 1 - rss(y[~n] - qq[~n]) / rss(y[~n] - ll[~n])
    corr = np.corrcoef((y - qq).T)
    sr = np.corrcoef(signal.T)
    amps = np.sqrt(rss(coef[-2:]))
    held = np.corrcoef((signal[~n, 0], y[~n, 0] - ref[~n, 0]))[0, 1]
    ps = np.corrcoef((y - ll).T)[1, 2]
    return dict(
        weeks=len(t),
        train=n.sum(),
        test=(~n).sum(),
        per=1 / f,
        amp=amps[0],
        amp1=amps[1],
        amp2=amps[2],
        r12=corr[1, 2],
        s12=sr[1, 2],
        train_r2=em[0],
        test_gain=gain[0],
        test1=gain[1],
        test2=gain[2],
        test_corr=held,
        quad_r2=qtg[0],
        quad_gain=qgain[0],
        quad1=qgain[1],
        quad2=qgain[2],
        lin_r12=ps,
        acctr=quad[2, 0],
        acctest=qtrain[2, 0],
        acc=qfull[2, 0],
        rms_lin=np.std((y - ll)[:, 0]),
        rms_quad=np.std((y - H @ qfull)[:, 0]),
    )


def catalogs():
    cs = (
        frame("cs")
        .astype({"KIC": int, "Necl": int})[["KIC", "Necl", "_RA", "_DE"]]
        .set_index("KIC")
    )
    k = frame("k1").astype({"KIC": int}).drop_duplicates("KIC").set_index("KIC")
    for s in ["Per", "Morph", "Kpmag", "Teff", "BJD0"]:
        cs[s] = pd.to_numeric(k[s], errors="coerce")
    c4 = frame("c4").astype({"KIC": int}).set_index("KIC")
    cs["c4"] = cs.index.isin(c4.index)
    cs["P3"] = pd.to_numeric(c4["P3"], errors="coerce")
    cs["b2"] = cs.index.isin(frame("b2").KIC.astype(int))
    cs["g1"] = cs.index.isin(frame("g1").KIC.astype(int))
    text = subprocess.check_output(
        ["pdftotext", "-layout", str(C / "bb25"), "-"]
    ).decode()
    cs["bb25"] = cs.index.isin(
        set(map(int, re.findall(r"(?<![\d.])\d{7,8}(?!\d)", text)))
    )
    cs["prior"] = cs.c4 | cs.b2 | cs.g1 | cs.bb25
    return cs


def main():
    allrows = {}
    cs = catalogs()
    print("prior", cs.sum(numeric_only=True), flush=True)
    for k in ranges():
        if not (C / k).exists():
            continue
        dr = C / (k + ".csv")
        if not dr.exists() or "force" in sys.argv:
            entries = []
            for i, g in reduce(k):
                assert len(g) == cs.loc[i, "Necl"], (i, len(g), cs.loc[i, "Necl"])
                b = bins(g)
                np.save(C / f"b{i}", b)
                entries.append({"KIC": i, "n": len(g), **stats(b)})
            pd.DataFrame(entries).to_csv(dr, index=False)
        allrows[k] = pd.read_csv(dr)
        print(k, len(allrows[k]), flush=True)
    R = cs.join(pd.concat(allrows.values()).set_index("KIC"))
    R.to_csv(C / "study.csv", float_format="%.9g")
    print("total records", R.n.sum(), R.n.count(), R.weeks.count())
    for tag in [0, 1]:
        f = R[R.prior == tag]
        print(
            f.nlargest(10, "quad_r2")[
                [
                    "Per",
                    "quad_r2",
                    "quad_gain",
                    "quad1",
                    "quad2",
                    "lin_r12",
                    "rms_lin",
                    "rms_quad",
                ]
            ].round(3)
        )
        print(
            f.nlargest(12, "train_r2")[
                [
                    "Per",
                    "per",
                    "P3",
                    "amp",
                    "train_r2",
                    "test_gain",
                    "test1",
                    "test2",
                    "test_corr",
                    "r12",
                    "s12",
                ]
            ]
            .round(3)
            .to_string()
        )


if __name__ == "__main__":
    main()
