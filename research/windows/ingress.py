"""Fit ingress times independently using only observations before each mid-sector gap."""

from event import *


def ramp(t, y, w, epoch):
    def fun(p):
        base, slope, amp, mid, length = p
        return (
            y - base - slope * t - amp * np.clip((t - mid) / length + 0.5, 0, 1)
        ) * w

    res = least_squares(
        fun,
        [np.median(y[t < -2]), 0, 32, -1, 0.8],
        bounds=([-200, -10, 0, -1.9, 0.08], [200, 10, 80, -0.3, 2]),
        loss="soft_l1",
        f_scale=2,
    )
    return [epoch + res.x[3], res.x[2], res.x[4], res.x[1], np.median(abs(fun(res.x)))]


def run():
    d = pd.read_csv("kernelseries.csv")
    rng = np.random.default_rng(589)
    out = []
    timing = {}
    for s in [2, 39]:
        a = d[(d.sector == s) & (d.dt < 1)]
        epoch = np.median(a.time - a.dt)
        for name in ["raw", "loss", "aperture"]:
            for span in [3, 4, 5, 6]:
                b = a[a.dt >= -span]
                t = b.dt.values
                y = b[name].values
                p = ramp(t, y, np.ones(len(t)), epoch)
                out.append([s, name, span, len(t), *p])
                if name == "loss" and span == 5:
                    _, j = np.unique(np.floor(t * 6), return_inverse=True)
                    # resample contiguous 4-hour blocks by exponential weights
                    timing[s] = np.array(
                        [p]
                        + [
                            ramp(
                                t,
                                y,
                                np.sqrt(rng.exponential(size=max(j) + 1)[j]),
                                epoch,
                            )
                            for _ in range(800)
                        ]
                    )[:, 0]
    z = pd.DataFrame(
        out,
        columns="sector type span n halfTime drop duration slope absResidual".split(),
    )
    print(z.round(4).to_string(index=False))
    z.to_csv("ingress.csv", index=False, float_format="%.11g")
    shape = pd.read_csv("shape.csv").iloc[0]
    og = shape.center - shape.flatHalf - shape.ingress / 2
    a = timing[2]
    b = timing[39]
    p = b - a
    fields = {
        "s2": a,
        "s39": b,
        "spacing": p,
        "predictedOGLE": b + p,
        "minusOGLE": b + p - og,
        "predicted2004": b - 6 * p,
        "predicted2026": b + 2 * p,
        "predicted2029": b + 3 * p,
    }
    r = pd.DataFrame(
        [[k, t[0], *np.percentile(t[1:], [2.5, 50, 97.5])] for k, t in fields.items()],
        columns="quantity fit q025 q50 q975".split(),
    )
    print("OGLE ingress", og)
    print(r.round(5))
    r.to_csv("edges.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run()
