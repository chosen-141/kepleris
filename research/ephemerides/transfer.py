"""Constrain the two physically motivated curves with independent two-mission photometry."""

from trends import *


def special(d, kic, mode):
    b = series(d[(d.kic == kic) & (d["mode"] == mode)])
    t = b.bkjd.to_numpy()
    y = b["shift"].to_numpy() * 60
    e = b.error.to_numpy() * 60
    k = b.file.str.startswith("K").to_numpy()
    years = (t - 2167.0) / 365.25
    if kic == 10666592:
        # Published stellar velocity polynomial, integrated to a light-time delay.
        template = (
            (34.9 * years**2 / 2 + 1.40 * years**3 / 3 + 0.033 * years**4 / 4)
            * 365.25
            * 86400
            / 299792458
        )
    else:
        template = -0.5 * 4.45e-10 * b.epoch.to_numpy() ** 2 * 86400
    train = solve(years[k], y[k], e[k], 1)
    lin = np.column_stack([np.ones(len(y)), years])
    extended = np.column_stack([lin, template])
    free = solve(years, y, e, extended)
    plain = solve(years, y, e, 1)
    fixed = solve(years, y - template, e, 1)
    X = np.column_stack([extended, 1.0 - k])
    step = solve(years, y, e, X)
    early = solve(years[k], y[k] - template[k], e[k], 1)
    offset = y - lin @ train[0]
    pred = template + lin @ (early[0] - train[0])
    label = "HAT-P-7 b" if kic == 10666592 else "TrES-2 b"

    def rms(x):
        return np.sqrt(np.average(x[~k] ** 2, weights=e[~k] ** -2))

    # Wild residual sign flips at whole observing-segment level under fixed template.
    rng = np.random.default_rng(548729)
    test = plain if kic == 10666592 else fixed
    h = (test[-1] * lin.T).sum(axis=0)
    r = test[2] / np.maximum(1 - h, 0.01)
    trial = rng.choice([-1, 1], size=(20000, len(y))) @ (r * free[-1][2])
    nullref = 0 if kic == 10666592 else 1
    ge = np.sum(abs(trial) >= abs(free[0][2] - nullref))
    details = []
    for j in np.where(~k)[0]:
        details.append(
            [
                label,
                mode,
                b.file.iloc[j],
                t[j],
                offset[j],
                e[j],
                pred[j],
                offset[j] - pred[j],
            ]
        )
    row = [
        label,
        mode,
        k.sum(),
        sum(~k),
        free[0][2],
        free[1][2],
        step[0][2],
        step[1][2],
        plain[3],
        fixed[3],
        free[3],
        free[4],
        rms(offset),
        rms(offset - pred),
        nullref,
        ge,
    ]
    return row, details


def run(d):
    rows = []
    points = []
    for k in [11446443, 10666592]:
        for mode in ["pdc", "sap", "linear"]:
            row, info = special(d, k, mode)
            rows.append(row)
            points.extend(info)
    a = pd.DataFrame(
        rows,
        columns="name variant K T ratio se step_ratio step_se linear_chi2 fixed_chi2 free_chi2 dof wrms_linear wrms_fixed null ge20000".split(),
    )
    b = pd.DataFrame(
        points,
        columns="name variant file bkjd offset error prediction remaining".split(),
    )
    a.to_csv("comparisons.csv", index=False, float_format="%.10g")
    b.to_csv("predictions.csv", index=False, float_format="%.10g")
    print(a.round(3).to_string(index=False))
    print(b[b.variant == "pdc"].round(2).to_string(index=False))


if __name__ == "__main__":
    run(read_parts("timings"))
