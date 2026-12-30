"""Return the deliberately masked samples to all control winners, then audit two nearby examples."""

from blind import *
from timing import pulse, coeff
from photometry import mad


def raw(kid, files):
    parts = []
    for name in files[files.kic == kid].file:
        _, q, _, t, _, y = extract(C / "nearby" / name)
        sigma = deltas(y[allow(t), 0])
        parts.append(
            np.stack([t, y[:, 0], np.full(len(t), sigma), y[:, 1], np.full(len(t), q)])
        )
    return np.concatenate(parts, axis=1)


def analyze(machine, r, series, focus):
    t, y, s, a, q = series
    p, e, h, sign = r.period, r.mid, r.width * step, r.sign
    old = allow(t)
    X = (t, y, s)
    Xi = tuple(i[old] for i in X)
    # After extending coverage, keep all epochs and durations fixed.
    shifts = np.arange(512) * p / 512
    offsets = (shifts > 0.75) & (shifts < p - 0.75)
    centers = (e + shifts[None, :] + p * np.arange(-3, 56)[:, None]).ravel()
    x, y2 = machine.matched(X, centers, h)
    a0, b0 = machine.matched(Xi, centers, h)
    x = x.reshape(-1, len(shifts)) * sign
    y2 = y2.reshape(-1, len(shifts))
    a0 = a0.reshape(-1, len(shifts)) * sign
    b0 = b0.reshape(-1, len(shifts))
    num = x.sum(0)
    den = y2.sum(0)
    exact = num[0] / np.sqrt(den[0])
    z = num / np.sqrt(den)
    std = z[offsets].std()
    med = np.median(z[offsets])
    leave = (num[0] - x[:, 0]) / np.sqrt(den[0] - y2[:, 0])
    dx = num - a0.sum(0)
    dv = den - b0.sum(0)
    ok = (dv > 0.000001) & offsets
    ztest = dx[ok] / np.sqrt(dv[ok])
    if dv[0] > 1e-6:
        new = dx[0] / dv[0]
        se = ztest.std() / np.sqrt(dv[0])
    else:
        new = se = np.nan
    # Exact same loss construction for raw aperture photometry.
    sap = machine.at((t, a, s), p, e, h)[1] * sign
    key = dict(
        kic=r.kic,
        width=r.width,
        sign=sign,
        days=p,
        mid=e,
        n=(y2[:, 0] > 0).sum(),
        positive=(x[:, 0] > 0).sum(),
        depth=num[0] / den[0],
        sap=sap,
        normalized=(exact - med) / std,
        noise=std / np.sqrt(den[0]),
        worst_delete_one=(leave.min() - med) / std,
        increment=new,
        increment_se=se,
        increment_frac=dv[0] / den[0],
    )
    if (r.kic in [9210020, 9209807]) and r.width == 12 and sign == 1:
        for i in np.where(y2[:, 0] > 0)[0]:
            center = e + p * (i - 3)
            pos = np.abs(t - center) < 0.6
            dt = t[pos] - center
            response = pulse(dt, h, step)
            w = (
                coeff(dt / h, response)
                if np.sum(np.abs(dt) > 0.75 * h) > 2 and (response @ response) > 0
                else None
            )
            core = np.abs(dt) < h * 0.5
            quarter = int(np.median(q[pos]))
            masked = ~old[pos]
            train = a0[i, 0] / b0[i, 0] if b0[i, 0] > 0 else np.nan
            focus.append(
                dict(
                    kic=r.kic,
                    q=quarter,
                    orbit=i - 3,
                    center=center,
                    n=core.sum(),
                    masked=np.sum(masked & core),
                    loss=x[i, 0] / y2[i, 0],
                    white_se=y2[i, 0] ** -0.5,
                    train=train,
                    impact=x[i, 0] / np.sqrt(den[0]),
                    delete_score=(leave[i] - med) / std,
                    alt=w @ y[pos] if w is not None else np.nan,
                )
            )
    return key


def main():
    machine = Search(C)
    table = pd.read_csv(D / "blind.csv")
    products = pd.concat(
        [pd.read_csv(p) for p in sorted((D / "inputs").glob("control*.csv"))]
    )
    output = []
    focus = []
    for kid, z in table[table.kic != 9146018].groupby("kic"):
        v = raw(kid, products)
        for row in z.itertuples():
            output.append(analyze(machine, row, v, focus))
    a = pd.DataFrame(output)
    a.to_csv(D / "unmasked.csv", index=False, float_format="%.10g")
    pd.DataFrame(focus).to_csv(D / "peak_events.csv", index=False, float_format="%.10g")
    print(a.nlargest(6, "normalized").round(3).to_string(index=False))
    print(
        a.query("width==12 and sign==1 and (kic==9210020 or kic==9209807)")
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
