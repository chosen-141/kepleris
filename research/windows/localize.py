"""Locate the pre-gap decrease separately in both sectors, ignoring all post-gap observations in the slope fit."""

from kernel import *


def center(v, x, y):
    r = np.hypot(x, y)

    def fn(p):
        dx, dy, amp, b, g, h = p
        return (
            v
            - amp * np.exp(-0.5 * ((x - dx) ** 2 + (y - dy) ** 2) / 0.65**2)
            - b
            - g * x
            - h * y
        )[r < 2.6]

    sol = least_squares(
        fn,
        [0, 0, 6, 0, 0, 0],
        bounds=([-1.5, -1.5, 0, -20, -10, -10], [1.5, 1.5, 50, 20, 10, 10]),
        loss="soft_l1",
        f_scale=0.6,
    )
    dx, dy, amp = sol.x[:3]
    return [dx, dy, np.hypot(dx, dy), amp, np.std(sol.fun)]


def run():
    rows = []
    checks = []
    for s in [2, 39]:
        t, m, x, y, c, q = difference(s)
        d = pd.read_csv("ingress.csv").query("sector==@s")
        for a in d.itertuples():
            u = t - c
            j = (u >= -a.span) & (u < 1)
            h = np.clip((t - a.halfTime) / a.duration + 0.5, 0, 1)
            mat = np.column_stack((np.ones(len(u)), u, -h))[j]
            v = np.linalg.lstsq(mat, m[j], rcond=None)[0][-1]
            rows.append([s, a.type, a.span, *center(v, x, y)])
    d = pd.DataFrame(rows, columns="sector timing span dx dy offset peak rms".split())
    d.to_csv("localize.csv", index=False, float_format="%.8g")
    print(d.groupby("sector").offset.describe())
    shape = pd.read_csv("shape.csv").iloc[0]
    ed = shape.center - shape.ingress / 2 - shape.flatHalf
    for (kind, span), g in pd.read_csv("ingress.csv").groupby(["type", "span"]):
        t1, t2 = g.sort_values("sector").halfTime
        p = t2 - t1
        center04 = t2 - 6 * p + shape.center - ed
        checks.append(
            [
                kind,
                span,
                p,
                (t2 + p - ed) * 24,
                3330.6891 - center04,
                t2 + 2 * p,
                t2 + 3 * p,
            ]
        )
    z = pd.DataFrame(
        checks,
        columns="timing span period offsetHours o2004minusCenter edge2026 edge2029".split(),
    )
    print(z.round(4).to_string(index=False))
    z.to_csv("variations.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run()
