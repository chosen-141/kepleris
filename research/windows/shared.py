"""Joint within-cadence sector permutations. Use the same shuffled dates across every target and aperture."""

from independent import *


def run(grouped=False):
    a = pd.read_csv("additional.csv").query('status=="ok"').copy()
    a["mode"] = np.select([a.dt > 0.013, a.dt > 0.005], [0, 1], 2)
    if grouped:
        a.loc[a.sector >= 80, "mode"] = 3
    prefix = "season_" if grouped else ""
    assert a.groupby("sector")["mode"].nunique().max() == 1
    ref = a.groupby("sector").agg(t=("t", "mean"), mode=("mode", "first"))
    a["idx"] = ref.index.get_indexer(a.sector)
    expected = (
        pd.read_csv("independent.csv").query('test=="mode"').set_index("name").expected
    )
    # Normalize by typical response to work with fractional changes
    for c in ["response", "aperture"]:
        a[c + "Scaled"] = a[c] / a.groupby("name")[c].transform("median")
    # control subtraction requires simultaneous peers
    control = []
    for n, g in a.groupby("name"):
        h = a[a.name != n]
        means = h.groupby("sector").median(numeric_only=True)
        q = g[g.sector.isin(h.groupby("sector").size().loc[lambda x: x >= 3].index)]
        slopes = []
        for c in ["responseScaled", "apertureScaled"]:
            v = q[c].values - means.loc[q.sector, c].values
            t = ref.loc[q.sector, "t"].values / 365.25
            X = np.column_stack((pd.get_dummies(q["mode"]).values, t))
            slopes.append(np.linalg.lstsq(X, v, rcond=None)[0][-1])
        control.append([n, len(q), *slopes, expected[n]])
    z = pd.DataFrame(control, columns="name n slope apSlope expected".split())
    print(z.round(4))
    z.to_csv(prefix + "peers.csv", index=False, float_format="%.7g")
    # Within-mode partial correlation using both reductions, taking their weaker signed value.
    rng = np.random.default_rng(8817)
    allstats = []
    for block in range(100):
        t = np.tile(ref.t.values, (1000, 1))
        for mode in sorted(ref["mode"].unique()):
            j = ref["mode"] == mode
            t[:, j] = rng.permuted(t[:, j], axis=1)
        if block == 0:
            t[0] = ref.t.values
        vals = []
        for n, g in a.groupby("name"):
            time = t[:, g.idx]
            y = g[["responseScaled", "apertureScaled"]].values
            for m in g["mode"].unique():
                j = g["mode"] == m
                y[j] -= y[j].mean(axis=0)
                time[:, j] -= time[:, j].mean(axis=1, keepdims=True)
            R = (
                (time @ y)
                / np.linalg.norm(time, axis=1)[:, None]
                / np.linalg.norm(y, axis=0)
            )
            vals.append(np.min(R * expected[n], axis=1))
        allstats.append(np.transpose(vals))
    u = np.vstack(allstats)
    test = u.mean(1)
    print("sectors", len(ref), "obs", test[0], "tail", np.sum(test >= test[0]))
    print("count positives", sum(u[0] > 0), np.mean((u > 0).sum(1) >= sum(u[0] > 0)))
    out = pd.DataFrame(
        {
            "name": z.name,
            "signedR": u[0],
            "raw": (u >= u[0]).mean(0),
            "maxT": (u.max(1)[:, None] >= u[0]).mean(0),
        }
    )
    print(out)
    out.to_csv(prefix + "joint.csv", index=False, float_format="%.7g")
    pd.DataFrame(
        [
            [
                len(ref),
                len(u),
                test[0],
                (test >= test[0]).sum(),
                (u[0] > 0).sum(),
                np.mean((u > 0).sum(1) >= sum(u[0] > 0)),
            ]
        ],
        columns="sectors panels meanR asStrong positive signTail".split(),
    ).to_csv(prefix + "permutations.csv", index=False)


if __name__ == "__main__":
    run()
    run(True)
