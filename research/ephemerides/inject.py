"""Recover prescribed timing trajectories from real-cadence synthetic transit windows."""

from fit import *
from trends import solve, series


def one(r, d, x, m, q, pred, rng, ntrial):
    # Refit amplitude and baseline analytically at every trial delay on a 3-s grid.
    tag, n, u, y, sig, dt = q
    z = d[d.file == tag].iloc[0]
    true = np.interp(u - z["shift"], x, m)
    X = np.column_stack([true, np.ones(len(u))])
    obs = y[:, 0]
    amp, offset = np.linalg.lstsq(X, obs, rcond=None)[0]
    err = obs - (amp * true + offset)
    # Random signs multiply all residuals from the same transit together.
    labels = np.unique(n, return_inverse=True)[1]
    signs = rng.choice([-1, 1], size=(ntrial, labels.max() + 1))
    # Shared grid, independent of which of the two tracks was injected.
    axis = np.arange(-240, 601, 3)
    templates = np.interp(u[None, :] - axis[:, None] / 60, x, m)
    templates -= templates.mean(axis=1, keepdims=True)
    templates /= np.linalg.norm(templates, axis=1, keepdims=True)
    sums = np.column_stack(
        [templates[:, labels == i] @ err[labels == i] for i in range(labels.max() + 1)]
    )
    blank = signs @ sums.T
    result = []
    for value in pred:
        synthetic = amp * np.interp(u - value / 60, x, m)
        score = blank + (templates @ synthetic)
        estimate = axis[np.argmax(score, axis=1)]
        # Check the first realization with a direct uncompressed flux matrix.
        assert (
            estimate[0]
            == axis[np.argmax(templates @ (synthetic + signs[0, labels] * err))]
        )
        result.append(estimate)
    return result


def main():
    rng = np.random.default_rng(65852)
    ntrial = 1024
    records = []
    a = read_parts("timings")
    for r in pd.read_csv("targets.csv").iloc[:2].itertuples():
        d = series(a[(a.kic == r.kic) & (a["mode"] == "pdc")]).reset_index(drop=True)
        t = (d.bkjd.to_numpy() - 2167) / 365.25
        if r.kic == 10666592:
            v = (
                (34.9 * t**2 / 2 + 1.4 * t**3 / 3 + 0.033 * t**4 / 4)
                * 365.25
                * 86400
                / 299792458
            )
        else:
            v = -0.5 * 4.45e-10 * d.epoch.to_numpy() ** 2 * 86400
        sig = d.error.to_numpy() * 60
        y = d["shift"].to_numpy() * 60
        pred = np.column_stack(
            [y - solve(t, y - shift * v, sig, 1)[2] for shift in (0, 1)]
        )
        estimates = np.zeros((len(d), 2, ntrial))
        for side in "KT":
            data = [extract(r, p) for p in sorted(W.glob(f"{r.kic}_{side}*.npz"))]
            data = [q for q in data if q is not None]
            x, m, h = template(r, data)
            for q in data:
                if q[0] not in set(d.file):
                    continue
                j = d.index[d.file == q[0]][0]
                estimates[j] = one(r, d, x, m, q, pred[j], rng, ntrial)
        A = np.column_stack([np.ones(len(t)), t, v])
        for allow in [0, 1]:
            X = (
                np.column_stack([A, d.file.str.startswith("T").to_numpy()])
                if allow
                else A
            )
            L = solve(t, y, sig, X)[-1]
            for j in [0, 1]:
                ratios = L[2] @ estimates[:, j, :]
                correct = ((ratios > 0.5) == bool(j)).sum()
                limits = (
                    (estimates[:, j, :] == -240) | (estimates[:, j, :] == 600)
                ).sum()
                records.append(
                    [
                        r.name,
                        allow,
                        j,
                        ntrial,
                        correct,
                        limits,
                        *np.quantile(ratios, [0.025, 0.5, 0.975]),
                    ]
                )
        print(r.name, flush=True)
    out = pd.DataFrame(
        records,
        columns="name mission_step injected trials nearer clipped low median high".split(),
    )
    print(out.to_string(index=False))
    out.to_csv("recovery.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    main()
