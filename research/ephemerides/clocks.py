"""Test replacing the Kepler timing baseline with published reductions."""

from trends import *
from transfer import special


def catalog(which):
    row = (
        pd.read_csv("../dynamics/sources.csv").set_index("file", drop=False).loc[which]
    )
    p = verify(row)
    with p.open() as f:
        k = next(i for i, s in enumerate(f) if s.startswith("KOI\t"))
    cols = {
        "times": ["KOI", "N", "tn", "O-C", "e_O-C", "f_O-C", "Over", "Out"],
        "rowe2": ["KOI", "n", "tn", "TTVn", "e_TTVn"],
    }[which]
    g = pd.read_csv(
        p,
        sep="\t",
        usecols=cols,
        skiprows=[*range(k), k + 1, k + 2],
        na_values=["", " ", "  "],
        nrows=32000,
    )
    # These tables are ordered by KOI. Require both complete targets and later identifiers.
    assert g.KOI.max() > 2.01 and g.KOI.is_monotonic_increasing
    if which == "times":
        g = g[(g.Out == 0) & (g.Over == 0) & (g["f_O-C"] != "*")].copy()
        g = g.rename(columns={"O-C": "y", "e_O-C": "e"})
    else:
        g = g.rename(columns={"TTVn": "y", "e_TTVn": "e", "n": "N"})
        g.y *= 1440
        g.e *= 1440
    return g[(g.e > 0) & (g.e < 5) & (abs(g.y) < 10) & (g.KOI <= 2.01)]


def load(r, g):
    z = g[g.KOI == float(r.koi[1:])]
    t = z.tn.to_numpy() + 67
    n = np.rint((t - r.epoch) / r.period)
    phase = t - r.epoch - n * r.period
    assert np.max(abs(phase)) < 0.01
    y = phase * 1440 + z.y.to_numpy()
    e = z.e.to_numpy()
    groups = np.searchsorted(
        [
            131,
            169,
            258,
            351,
            444,
            540,
            630,
            735,
            808,
            906,
            1000,
            1100,
            1181,
            1270,
            1375,
            1470,
            1559,
        ],
        t,
    )
    rows = []
    for h in np.unique(groups):
        i = groups == h
        if sum(i) < 2:
            continue
        obs = y[i]
        sig = e[i]
        w = 1 / np.maximum(sig, np.median(sig) / 2) ** 2
        for j in range(4):
            center = np.average(obs, weights=w)
            z = (obs - center) / np.hypot(sig, np.median(sig))
            w = (1 + (z / 2.5) ** 2) ** -0.5 / np.maximum(sig, np.median(sig) / 2) ** 2
        error = max(sum(w) ** -0.5, np.linalg.norm(w * (obs - center)) / sum(w))
        epoch = np.average(n[i], weights=w)
        rows.append(
            dict(
                kic=r.kic,
                epoch=epoch,
                bkjd=r.epoch + r.period * epoch,
                events=sum(i),
                n=0,
                shift=center,
                error=error,
                depth=1,
                err_depth=0.01,
                file="K" + str(h),
                ok=True,
                mode="pdc",
            )
        )
    return pd.DataFrame(rows)


def main():
    a = read_parts("timings")
    b = pd.read_csv("targets.csv")
    rows = []
    detail = []
    for which in ["times", "rowe2"]:
        g = catalog(which)
        for r in b.head(2).itertuples():
            q = load(r, g)
            detail.append(q.assign(source=which))
            z = pd.concat(
                [
                    q,
                    a[
                        (a.kic == r.kic)
                        & a.file.str.startswith("T")
                        & (a["mode"] == "pdc")
                    ],
                ]
            )
            est = estimate(r, z, "pdc")
            test = special(z, r.kic, "pdc")[0]
            rows.append(
                [
                    r.name,
                    which,
                    len(q),
                    sum(q.events),
                    *est[13:15],
                    *test[4:6],
                    *test[12:14],
                ]
            )
    d = pd.DataFrame(
        rows,
        columns="name source quarters events ms_yr error ratio ratio_error wrms_linear wrms_fixed".split(),
    )
    print(d.to_string(index=False))
    d.to_csv("clocks.csv", index=False, float_format="%.9g")
    pd.concat(detail)[
        ["source", "kic", "file", "events", "bkjd", "epoch", "shift", "error"]
    ].to_csv("published.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
