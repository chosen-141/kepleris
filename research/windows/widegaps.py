"""Compare unfiltered pre-gap flux drops with the same field in other sectors."""

from kernel import *
from wide import fetch, ThreadPoolExecutor


def work(z):
    s = z.sector
    path = C / f"gapcontrol{s}.json"
    if path.exists():
        return json.loads(path.read_text())
    try:
        a, meta = fetch(s, True)
        t, m, x, y, c, q = difference(s, a, z.time)
        u = t - c
        j = (u <= 0.01) & (u >= -0.55)
        h = (u < -2) & (u > -3.5)
        r = np.hypot(x, y)
        g = np.exp(-0.5 * (r / 0.77) ** 2)
        w = g.sum() * g / (g @ g)
        if min(sum(j), sum(h)) < 6:
            raise ValueError("sparse")
        v = np.median(m[h], 0) - np.median(m[j], 0)
        score = v @ w
        # require core morphology as well as a deep loss
        sim = (v @ g) / (np.linalg.norm(g) * np.linalg.norm(v))
        out = meta + [
            int(j.sum()),
            int(h.sum()),
            float(score),
            float(v[r < 1.65].sum()),
            float(r[v.argmax()]),
            float(sim),
            float(np.median(q[j])),
            float(np.median(q[h])),
            "ok",
        ]
        path.write_text(json.dumps(out, default=float))
        print(s, round(score, 2), round(sim, 2), flush=True)
        return out
    except Exception as e:
        print(s, str(e)[:90], flush=True)
        return [s] + [None] * 14 + [str(e)[:90]]


if __name__ == "__main__":
    d = pd.read_csv("gaps.csv")
    with ThreadPoolExecutor(3) as pool:
        rows = list(pool.map(work, d.itertuples(index=False)))
    pd.DataFrame(
        rows,
        columns="sector url sha256 n size x y during before weighted aperture peakOffset similarity fieldDuring fieldBefore status".split(),
    ).sort_values("weighted", ascending=False).to_csv(
        "widegaps.csv", index=False, float_format="%.10g"
    )
