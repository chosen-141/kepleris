"""How often do off-date windows as large as the LMC-08817 loss occur?"""

from short import *


def contrast(data, c):
    t, m, pc, w, ap, psf, r = data
    j = (t >= c - 0.17) & (t < c + 0.05)
    if (
        j.sum() < 4
        or sum((t >= c - 1.5) & (t < c - 0.34)) < 14
        or sum((t > c + 0.34) & (t < c + 1.5)) < 14
    ):
        return
    image = reduce(t, m, pc, c)[j].mean(0)
    return [j.sum(), image @ w, image @ ap, r[image.argmax()]]


def run():
    rows = []
    for s in pd.read_csv("tesslog.csv").query('status=="ok"').sector:
        data = load(s)
        for c in np.arange(np.ceil(data[0].min()) + 1.5, data[0].max() - 1, 0.25):
            a = contrast(data, c)
            if a:
                rows.append([s, c, *a])
    d = pd.DataFrame(rows, columns="sector t n signal aperture radius".split())
    z = d[d.t == 10046.5].iloc[0]
    print(z)
    d = d[abs(d.t - 10046.5) > 1.5].copy()
    d.to_csv(C / "short_controls.csv", index=False)
    x = []
    for k, v in [
        ("sector64", d[d.sector == 64]),
        ("all", d),
        ("fast", d[d.sector >= 61]),
    ]:
        a = (v.signal >= z.signal) & (v.aperture >= z.aperture)
        x.append(
            [
                k,
                len(v),
                sum(v.signal >= z.signal),
                sum(a),
                sum(a & (v.radius < 1)),
                np.percentile(v.signal, 99),
                np.median(abs(v.signal)) * 1.4826,
            ]
        )
    print(x)
    pd.DataFrame(
        x, columns="sample windows asStrong both bothCentral p99 robustScale".split()
    ).to_csv("placebo.csv", index=False)
    d.sort_values("signal", ascending=False).head(50).to_csv(
        "strongest.csv", index=False, float_format="%.8g"
    )
    print(d[d.sector == 64].nlargest(4, "signal"))


if __name__ == "__main__":
    run()
