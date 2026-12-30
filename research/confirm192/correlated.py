"""Exploratory quarter-level generalized least squares for all peaks and known planets."""

from timing import *
from scipy.linalg import solve
from controltest import extract
from blind import step


def getcov(t, y, step, off):
    # Clip only the training residuals. Use constant normalization for every lag so that
    # zero-filled autocovariance, Bartlett taper and diagonal shrinkage stay positive.
    g = np.rint((t - t[0]) / step).astype(int)
    assert len(np.unique(g)) == len(t)
    sim = y - median_filter(y, 101, mode="reflect")
    scale = mad(sim[off])
    residual = np.zeros(g[-1] + 1)
    residual[g[off]] = np.clip(sim[off] - np.median(sim[off]), -5 * scale, 5 * scale)
    ac = np.zeros(65)
    ac[0] = (residual @ residual) / off.sum()
    for i in range(1, 36):
        ac[i] = 0.85 * (1 - i / 36) * (residual[:-i] @ residual[i:]) / off.sum()
    return ac


def score(t, y, sap, cov, p, e, h, trial, q):
    out = []
    for n in np.unique(np.rint((t - e) / p).astype(int)):
        center = e + n * p
        lo, hi = t.searchsorted([center - 0.60, center + 0.60])
        dt = t[lo:hi] - center
        if min(np.sum(dt < -0.16), np.sum(dt > 0.16)) < 2:
            continue
        if np.sum(np.abs(dt) < 0.5 * h) < 1:
            continue
        tr = pulse(dt, h, step)
        design = np.column_stack([np.ones(len(dt)), dt, -tr])
        index = np.rint((dt - dt[0]) / step).astype(int)
        matrix = cov[np.abs(index[:, None] - index[None, :])]
        z = solve(matrix, design, assume_a="pos", check_finite=False)
        beta = np.linalg.solve(design.T @ z, z.T)[-1]
        d = beta @ y[lo:hi]
        a = beta @ sap[lo:hi]
        err = np.sqrt(beta @ matrix @ beta)
        out.append([q, n, d, a, err])
    return out


def fit(a, sign):
    a = np.array(a)
    if len(a) < 2:
        return dict(n=len(a))
    q, n, y, sap, s = a.T
    y = y * sign
    sap = sap * sign
    info = s**-2
    w = info / info.sum()
    dep = w @ y
    formal = np.sqrt(1 / info.sum())
    # Delete each quarter and every single event in turn. The formal model ignores covariance drift.
    jack = np.array([np.average(y[q != g], weights=info[q != g]) for g in np.unique(q)])
    single = (info @ y - info * y) / np.sqrt(info.sum() - info)
    odd = n % 2 != 0
    return dict(
        n=len(a),
        q=len(jack),
        support=np.sum(y > 0),
        depth=dep,
        sap=w @ sap,
        model_error=formal,
        model_score=dep / formal,
        min_delete=single.min(),
        quarter_error=jack.std() * np.sqrt(len(jack) - 1),
        odd=np.average(y[odd], weights=info[odd]) if np.any(odd) else np.nan,
        even=np.average(y[~odd], weights=info[~odd]) if np.any(~odd) else np.nan,
    )


def main():
    files = pd.concat(
        [pd.read_csv(p) for p in sorted((D / "inputs").glob("control*.csv"))]
    )
    peaks = pd.read_csv(D / "blind.csv")
    result = []
    for kid, group in peaks.groupby("kic"):
        tests = [
            [f"{r.width}_{r.sign}", r.period, r.mid, r.width * step, r.sign]
            for r in group.itertuples()
        ]
        if kid == 9146018:
            tests.extend([[k, p, e, h, 1] for k, (p, e, h, _) in clocks.items()])
        paths = (
            sorted(C.glob("*_llc.fits"))
            if kid == 9146018
            else [C / "nearby" / name for name in files[files.kic == kid].file]
        )
        accum = {s[0]: [] for s in tests}
        for f in paths:
            _, q, _, t, _, vals = extract(f)
            valid = np.ones(len(t), bool)
            for key, p, e, h, sign in tests:
                valid &= np.abs((t - e + 0.5 * p) % p - 0.5 * p) > h
            cov = getcov(t, vals[:, 0], step, valid)
            for key, p, e, h, sign in tests:
                ok = allow(t, key) if kid == 9146018 else np.ones(len(t), bool)
                accum[key] += score(t[ok], *vals[ok].T, cov, p, e, h, key, q)
        for key, p, e, h, sign in tests:
            result.append(
                dict(
                    kic=kid,
                    trial=key,
                    period=p,
                    mid=e,
                    hours=h * 24,
                    sign=sign,
                    **fit(accum[key], sign),
                )
            )
    z = pd.DataFrame(result)
    z.to_csv(D / "correlated.csv", index=False, float_format="%.10g")
    print(z[z.kic == 9146018].round(3).to_string(index=False))
    print(
        z[z.kic != 9146018].nlargest(5, "model_score").round(3).to_string(index=False)
    )


if __name__ == "__main__":
    main()
