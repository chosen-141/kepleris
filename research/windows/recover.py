"""Empirical temporal sensitivity of the multi-night search on the selected field."""

from event import *
from singles import detect
from types import SimpleNamespace


def run():
    t, m, e = series(target)
    q = (t >= 9700) & (abs(t - 10381.591732) > 2)
    t, m, e = t[q], m[q], e[q]
    r = SimpleNamespace(name=target, P=catalog().loc[target].P)
    assert not detect(r, t, m, e)
    p = pd.read_csv("shape.csv").iloc[0]
    rng = np.random.default_rng(87431)
    centers = rng.uniform(t.min() + 10, t.max() - 10, 5000)
    rows = []
    for scale in [0.25, 0.5, 1.0]:
        for mag in [0.04, p.mag, 0.12]:
            found = []
            strong = []
            scores = []
            for c in centers:
                y = profile(
                    t,
                    0,
                    c,
                    p.flatHalf * scale,
                    p.ingress * scale,
                    p.egress * scale,
                    mag,
                )
                h = detect(r, t, m + y, e)
                a = max([z[-1] for z in h if z[2] - 1 <= c <= z[3] + 2], default=0.0)
                found.append(a > 0)
                scores.append(a)
                strong.append(
                    np.sum(
                        np.unique(np.floor(t[y >= 0.75 * mag]), return_counts=True)[1]
                        >= 3
                    )
                    >= 2
                )
            strong = np.array(strong)
            rows.append(
                [
                    scale,
                    scale * p.duration,
                    mag,
                    len(centers),
                    sum(found),
                    sum(strong),
                    np.sum(strong & found),
                    np.sum(np.array(scores) >= 44.23696),
                ]
            )
    z = pd.DataFrame(
        rows,
        columns="scale days mag trials found sampled foundSampled asStrong".split(),
    )
    z.to_csv("recovery.csv", index=False, float_format="%.8g")
    print(z)


if __name__ == "__main__":
    run()
