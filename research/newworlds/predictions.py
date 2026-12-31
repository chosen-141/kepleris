"""TESS transfer test at extrapolated timings with matched-filter phase controls."""

from measure import *


def evaluate(u, t, w, d, ing, c, sig, widths, shifts):
    # Simultaneous event-wise quadratic background projection, depth on common template.
    a, b = np.searchsorted(u[:, 0], [t - 2.6 * d / 1440, t + 2.6 * d / 1440])
    z = u[a:b]
    x = (z[:, 0] - t) * 1440
    if (
        min(((x < -d) & (x > -2.6 * d)).sum(), ((x > d) & (x < 2.6 * d)).sum())
        < 0.39 * d
        or (abs(x) < d).sum() < 0.83 * d
    ):
        return
    Y = z[:, 1:]
    Y = Y - np.median(Y, axis=0)
    s = np.maximum(sig, 1.0)
    A = np.column_stack([np.ones(len(x)), x / d, (x / d) ** 2])
    Q = np.linalg.qr(A, mode="reduced")[0]
    Y -= Q @ (Q.T @ Y)
    Y = np.clip(Y, -5 * s, 5 * s)
    Y -= Q @ (Q.T @ Y)
    U = 2 * abs(x[:, None] - shifts) / widths
    M = np.clip(0.5 + (1 - U) * widths / (2 * ing), 0, 1) * (1 - c * U**2)
    M -= Q @ (Q.T @ M)
    return np.stack([M.T @ Y / (s * s), (M * M).sum(axis=0)[:, None] / (s * s)])


def test(k, r, pr, rate, rng):
    events = []
    bank = []
    details = []
    D = r.koi_duration * 60
    ratios = np.arange(0.65, 1.651, 0.05).round(3)
    delta = np.arange(-60, 61, 10)
    full, dh = np.meshgrid(ratios, delta, indexing="ij")
    for a in inv[(inv.kic == r.kepid) & (inv.mission == "T")].itertuples():
        u = np.load(V / (a.key + ".npy"))
        ts = u[:, 0]
        sig = 1.048 * np.median(abs(np.diff(u[:, 1:], axis=0)), axis=0)
        centers = r.koi_time0bk + np.arange(0, 500) * r.koi_period
        for t in centers[(centers >= ts[0]) & (centers <= ts[-1])]:
            expected = pr.width + rate * (t - 850) / 365.25

            def calc(v, broad=False):
                w = (
                    pr.width * full.ravel()
                    if broad
                    else np.repeat([pr.width, expected], len(delta))
                )
                h = dh.ravel() if broad else np.tile(delta, 2)
                return evaluate(u, v, pr.width, D, pr.ramp, pr.curve, sig, w, h)

            obs = calc(t, True)
            if obs is None:
                continue
            ctrl = []
            for v in rng.uniform(ts[0], ts[-1], 450):
                if min(abs(v - centers)) < 0.8:
                    continue
                j = calc(v)
                if j is not None:
                    ctrl.append(j)
                if len(ctrl) >= 175:
                    break
            if len(ctrl) < 40:
                continue
            bank.append(np.stack(ctrl))
            events.append((calc(t), obs))
            details.append(
                dict(
                    koi=k,
                    sector=a.segment,
                    time=t,
                    control=len(ctrl),
                    static=pr.width,
                    linear=expected,
                )
            )
    if not bank:
        return [], [], []
    output = []
    profiles = []
    boot = sum(b[rng.integers(len(b), size=5000)] for b in bank)
    for j in [0, 1]:
        score = lambda a: a[..., 0, :, j] / np.sqrt(a[..., 1, :, j])
        subset = sum(a for a, b in events)
        wide = sum(b for a, b in events)
        ns = score(boot)
        ref = score(subset)
        s = score(wide).reshape(full.shape)
        fi, fj = np.unravel_index(np.argmax(s), s.shape)
        flux = ["SAP", "PDC"][j]
        for ix, q in enumerate(s):
            m = np.argmax(q)
            idx = ix * len(delta) + m
            profiles.append(
                dict(
                    koi=k,
                    flux=flux,
                    width=ratios[ix] * pr.width,
                    dt=delta[m],
                    score=q[m],
                    depth=wide[0, idx, j] / wide[1, idx, j],
                )
            )
        z = ref.max()
        output.append(
            dict(
                koi=k,
                n=len(bank),
                flux=flux,
                static_peak=ref[: len(delta)].max(),
                linear_peak=ref[len(delta) :].max(),
                static0=ref[len(delta) // 2],
                linear0=ref[len(delta) + len(delta) // 2],
                dt=delta[np.argmax(ref) % len(delta)],
                control95=np.quantile(ns.max(axis=1), 0.95),
                larger=(ns.max(axis=1) >= z).sum(),
                p_rank=(1 + (ns.max(axis=1) >= z).sum()) / 5001,
                best_width=full[fi, fj] * pr.width,
                best_score=s[fi, fj],
            )
        )
    return output, details, profiles


if __name__ == "__main__":
    rng = np.random.default_rng(4701)
    res = []
    ev = []
    prof = []
    for k in [103.01, 319.01, 872.01, 377.01, 377.02]:
        pr = pd.read_csv("profiles.csv")
        pr = pr[(pr.koi == k) & (pr.flux == "PDC")].iloc[0]
        rt = pd.read_csv("trends.csv")
        rate = (
            rt[(rt.koi == k) & (rt.flux == "PDC") & rt.season & (rt.value == "width")]
            .iloc[0]
            .slope
        )
        a, b, c = test(k, targets.loc[k], pr, rate, rng)
        res += a
        ev += b
        prof += c
        print(k, a, flush=True)
    for key, table in zip(
        ["transfer", "transfer_windows", "transfer_scan"], [res, ev, prof]
    ):
        pd.DataFrame(table).to_csv(key + ".csv", index=False, float_format="%.9g")
