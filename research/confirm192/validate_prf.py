"""Cross-half blank tests, independent Gaia astrometry, and template-perturbation responses."""

from spatial import *


def main():
    reps = 8192
    rng = np.random.default_rng(150693)
    cache = {}
    for f in sorted(C.glob("*lpd*gz")):
        info, t, ap, p, s, step, flux, alternatives = prepare(f, True)
        q = info["q"]
        split = (t[0] + t[-1]) / 2
        off = allow(t, what="ABCbcd")
        print(q, flush=True)
        for k, (period, e, h, dep) in clocks.items():
            ok = allow(t, k)
            centers = e + period * np.arange(-20, 260)
            centers = centers[(centers > t.min() - h) & (centers < t.max() + h)]
            on = list(diffs(t[ok], flux[ok], step, centers, h))
            if not on:
                continue
            noise = list(
                diffs(t[off], flux[off], step, np.arange(t.min(), t.max(), h * 0.50), h)
            )
            times = np.array([d[0] for d in noise])
            v = np.array([a / np.sqrt(b) for _, a, b in noise])
            for side in (1, -1):
                train = v[(times - split) * side < -1.75 * h]
                test = v[(times - split) * side > 1.75 * h]
                if min(len(train), len(test)) < 16:
                    continue
                cov = noise_matrix(train)
                mode = cov @ ap
                fit = estimator(
                    cov,
                    np.column_stack([p, alternatives[0], mode / np.linalg.norm(mode)]),
                )[:2]
                w = np.vstack([ap, fit])
                # Propagate miscentered normalized templates through the full linear operator.
                response = w @ alternatives.T
                err = np.einsum("ij,ij->i", w @ cov, w) ** 0.5
                normalized = test @ w.T
                for center, loss, scale in on:
                    if (center - split) * side <= 1.75 * h:
                        continue
                    indices = rng.integers(len(test), size=reps)
                    cache.setdefault(k, []).append(
                        (
                            q,
                            w @ loss,
                            err * scale**0.5,
                            normalized[indices] * scale**0.5,
                            response,
                        )
                    )
    rows = []
    for k, lst in cache.items():
        x = np.stack([v[1] for v in lst])
        w = np.stack([v[2] for v in lst]) ** -2
        w /= w.sum(0)
        means = (w * x).sum(0)
        null = sum(w[i] * l[3] for i, l in enumerate(lst))
        response = sum(w[i, :, None] * l[4] for i, l in enumerate(lst))
        for ix, key in enumerate(("aperture", "primary_orth", "companion_orth")):
            # For companion 95% bound divide the loss upper limit by the smallest response.
            samples = null[:, ix]
            sensitivity = response[ix].min()
            upper = (
                (means[ix] - np.quantile(samples, 0.05)) / sensitivity
                if key == "companion_orth"
                else np.nan
            )
            rows.append(
                dict(
                    signal=k,
                    component=key,
                    n=len(lst),
                    q=len(set(x[0] for x in lst)),
                    mean=means[ix],
                    off_sd=samples.std(ddof=1),
                    off_mad=mad(samples),
                    off_mean=samples.mean(),
                    r_sum=np.corrcoef(samples, null[:, 0])[0, 1],
                    tail=(1 + np.sum(samples >= means[ix])) / (1 + reps),
                    min_response=sensitivity,
                    max_response=response[ix].max(),
                    upper95=upper,
                    draws=reps,
                )
            )
    pd.DataFrame(rows).to_csv(D / "crosscheck.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
