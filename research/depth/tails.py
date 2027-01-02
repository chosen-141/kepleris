"""Ignore orbital phase. Test whether the lower flux tail itself changes."""

from validate import *


def run():
    rng = np.random.default_rng(331)
    rows = []
    for r in pd.read_csv("targets.csv").itertuples(index=False):
        t, p, f, s = phot(info(r), "4I")
        vals = []
        samples = []
        for j in [t < 6700, t >= 9000]:
            y = f[j]
            n = len(y)
            # asymmetry relative to bright tail to reduce noise-floor effects
            a, b, c = np.quantile(y, [0.03, 0.5, 0.97])
            days, g = np.unique(np.floor(t[j] / 30), return_inverse=True)
            v = []
            order = np.argsort(y)
            for _ in range(10):
                freq = rng.exponential(size=(200, len(days)))[:, g[order]]
                cs = freq.cumsum(1)
                q = [
                    y[order][np.argmax(cs >= cs[:, -1, None] * x, axis=1)]
                    for x in [0.03, 0.5, 0.97]
                ]
                v.extend(2 * q[1] - q[0] - q[2])
            samples.append(np.array(v))
            vals.extend([n, len(days), a, b, c, 2 * b - a - c])
        diff = (samples[1] - samples[0]) * np.sign(r.dd1)
        rows.append([r.name, *vals, *np.quantile(diff, [0.025, 0.5, 0.975])])
    tab = pd.DataFrame(
        rows,
        columns="name n0 blocks0 q03a medianA q97a depthA n1 blocks1 q03b medianB q97b depthB low central high".split(),
    )
    tab.to_csv("tails.csv", index=False, float_format="%.7g")


if __name__ == "__main__":
    run()
