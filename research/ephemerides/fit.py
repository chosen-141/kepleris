"""Mission-independent, exposure-averaged symmetric transit profile timing."""

from targets import *
import sys
from scipy.optimize import least_squares


def extract(r, path):
    tag = path.stem.split("_")[1]
    dt = 29.4244 if tag[0] == "K" else 2.0
    with np.load(path) as z:
        t = z["t"]
        p = z["p"].astype(float)
        s = z["s"].astype(float)
    ind = np.rint((t - r.epoch) / r.period).astype(int)
    T = r.duration * 60
    out = []
    for n in np.unique(ind):
        j = ind == n
        u = (t[j] - r.epoch - n * r.period) * 1440
        g = u / T
        base = abs(g) > 0.77
        central = abs(g) < 0.59
        if min(sum(g < -0.77), sum(g > 0.77)) < max(2, 0.65 * T / dt) or sum(
            central
        ) < max(3, 0.82 * T / dt):
            continue
        if min(sum((g > 0) & central), sum((g < 0) & central)) < 1:
            continue
        f = np.column_stack(
            [p[j] / np.median(p[j]), s[j] / np.median(s[j]), p[j] / np.median(p[j])]
        )
        parts = []
        for deg, col in [(2, [0, 1]), (1, [2])]:
            v = f[:, col]
            X = np.vander(g, deg + 1)
            pred = X @ np.linalg.lstsq(X[base], v[base], rcond=None)[0]
            parts.append(1e6 * (1 - v / pred))
        y = np.column_stack(parts)
        noise = np.maximum(20.0, 1.04836 * np.median(abs(np.diff(y, axis=0)), axis=0))
        if not np.all(np.isfinite(y)):
            continue
        out.append((n, u, y, noise))
    if not out:
        return
    u, y = map(np.concatenate, zip(*[q[1:3] for q in out]))
    use = abs(u) <= 0.76 * T
    n = np.repeat([q[0] for q in out], [len(q[1]) for q in out])[use]
    u, y = u[use], y[use]
    noise = np.median([q[3] for q in out], axis=0)
    return tag, n, u, y, noise, dt


def profile(r, dt, flat=0.15):
    # Fit an empirical exposure-averaged profile with variable flat core, limb slope and contact duration.
    x = np.arange(-2 * r.duration * 60, 2 * r.duration * 60, 0.10)
    h = max(1, round(dt / 0.10))

    def values(z):
        width, edge, limb = z
        u = np.abs(x) / (r.duration * 30 * width)
        v = np.clip((1 - u) / edge, 0, 1)
        flux = v**1.25 * (1 - limb * u**2)
        start = np.r_[np.zeros(h // 2), flux, np.zeros(h - h // 2)]
        c = np.cumsum(start)
        return (c[h:] - c[:-h]) / h

    return x, values


def template(r, data):
    dt = data[0][-1]
    x, model = profile(r, dt)
    u = np.concatenate([a[2] for a in data])
    y = np.concatenate([a[3][:, 0] for a in data])
    # Phase-bin the observations to fit one common shape, excluding outliers by medians.
    t = np.round(u).astype("i")
    v = (
        pd.DataFrame(dict(t=t, u=u, y=y))
        .groupby("t")
        .agg({"u": "mean", "y": "median", "t": "size"})
    )

    def loss(z):
        m = np.interp(v.u - z[3], x, model(z[:3]))
        return (m * z[4] - v.y / r.depth) * np.sqrt(v.t)

    fit = least_squares(
        loss,
        [1, 0.31, 0.21, 0, 1],
        bounds=(
            [0.65, 0.05, -0.15, -0.25 * r.duration * 60, 0.2],
            [1.35, 1, 0.65, 0.25 * r.duration * 60, 1.7],
        ),
    )
    a = fit.x[:3]
    y = model(a)
    # Eliminate sub-grid registration offsets by averaging each pair at ±x.
    y = (y + np.interp(-x, x, y)) / 2
    return x, y, a


def fit_segment(r, a, x, model, shape):
    tag, n, u, y, sig, dt = a
    T = r.duration * 60
    ordinal, labels = np.unique(n, return_inverse=True)
    if len(ordinal) < 2:
        return
    for mode, col in [("pdc", 0), ("sap", 1), ("linear", 2)]:
        obs = y[:, col]
        scale = sig[col]

        def loss(z):
            m = np.interp(u - z[0], x, model)
            return (obs - (z[1] * m + z[2])) / scale

        fit = least_squares(
            loss,
            [0.0, r.depth, 0],
            bounds=([-0.24 * T, 0, -r.depth], [0.24 * T, 2 * r.depth, r.depth]),
            loss="soft_l1",
            f_scale=2.5,
            x_scale=[T / 15, r.depth, r.depth * 0.1],
            max_nfev=24,
        )
        shift, depth, baseline = fit.x
        q = loss(fit.x)
        m = np.interp(u - shift, x, model)
        d = np.interp(u - shift, x, np.gradient(model, x))
        J = np.column_stack([-depth * d, m, np.ones(len(u))]) / scale
        weights = (1 + (q / 2.5) ** 2) ** (-1.5)
        B = np.linalg.pinv((J.T * weights) @ J)
        scores = B @ (J.T * (q / (1 + (q / 2.5) ** 2) ** 0.5))
        C = np.array([np.bincount(labels, weights=v) for v in scores])
        err = np.maximum(
            np.sqrt(abs(B.diagonal())),
            np.linalg.norm(C, axis=1) * np.sqrt(len(ordinal) / (len(ordinal) - 1)),
        )
        ew = (d**2) * weights
        epoch = np.average(n, weights=ew) if ew.sum() else n.mean()
        yield [
            r.kic,
            tag,
            mode,
            len(ordinal),
            len(u),
            epoch,
            r.epoch + epoch * r.period,
            shift,
            err[0],
            depth,
            err[1],
            scale,
            np.std(q) * scale,
            fit.success and not fit.active_mask.any(),
            *shape,
        ]


def go():
    rows = []
    for r in pd.read_csv("targets.csv").itertuples():
        for s in ["K", "T"]:
            files = sorted(W.glob(f"{r.kic}_{s}*.npz"))
            data = [a for p in files if (a := extract(r, p)) is not None]
            if not data:
                continue
            x, model, shape = template(r, data)
            for a in data:
                rows.extend(fit_segment(r, a, x, model, shape))
        print(r.name, len(rows), flush=True)
    write_parts(
        "timings",
        pd.DataFrame(
            rows,
            columns="kic file mode events n epoch bkjd shift error depth err_depth scatter rms ok width edge limb".split(),
        ),
    )


if __name__ == "__main__":
    go()
