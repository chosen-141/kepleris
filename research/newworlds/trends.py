"""Slope uncertainty by deleting observing segments. Kepler and TESS stay separate."""

from screen import *
from scipy.stats import t as student


def trend(g, v, season=False):
    q = g.segment.values
    K = g.mission.iloc[0] == "K"
    x = (g.t.values - 850) / 365.25
    if season and K:
        X = np.array([x, *np.eye(4)[q % 4].T]).T
    else:
        X = np.column_stack([x, np.ones(len(x))])
    y = g[v].values
    se = g["e" + v].values
    w = 1 / np.sqrt(se**2 + (0.5 * np.median(se)) ** 2)

    def fit(i):
        a = X[i] * w[i, None]
        b = y[i] * w[i]
        return np.linalg.lstsq(a, b, rcond=None)[0]

    b = fit(slice(None))
    r = y - X @ b
    uniq = np.unique(q)
    leave = np.array([fit(q != s)[0] for s in uniq])
    sejack = np.std(leave) * np.sqrt(len(uniq) - 1)
    noise = np.sqrt(
        np.linalg.pinv((X.T * w**2) @ X)[0, 0]
        * max(1, np.sum((w * r) ** 2) / (len(x) - X.shape[1]))
    )
    e = max(noise, sejack)
    p = student.sf(abs(b[0]) / e, len(uniq) - X.shape[1]) * 2
    return dict(
        n=len(g),
        segments=len(uniq),
        t0=g.t.min(),
        t1=g.t.max(),
        slope=b[0],
        jack=sejack,
        floor=noise,
        err=e,
        snr=b[0] / e,
        p=p,
        lo_delete=leave.min(),
        hi_delete=leave.max(),
        pivot=np.mean(b[1:]),
    )


def run(data):
    results = []
    for key, g in data.groupby(["mission", "koi", "flux", "variant", "eclipse"]):
        m, k, f, a, j = key
        for v in ["width", "depth", "shift"] + (
            ["ramp", "curve"] if a in ["free", "cubic", "exact"] else []
        ):
            for season in [False, True] if m == "K" else [False]:
                z = trend(g, v, season)
                results.append(
                    dict(
                        mission=m,
                        koi=k,
                        flux=f,
                        variant=a,
                        eclipse=j,
                        value=v,
                        season=season,
                        **z,
                    )
                )
    return pd.DataFrame(results)


if __name__ == "__main__":
    x = run(pd.concat([pd.read_csv(f + ".csv") for f in ["k13", "others"]]))
    x.to_csv("trends.csv", index=False, float_format="%.10g")
    print(
        x[(x.flux == "PDC") & (x.value == "width") & (~x.season)]
        .round(3)
        .to_string(index=False)
    )
