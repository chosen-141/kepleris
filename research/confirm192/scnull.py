"""Short-cadence residuals on exactly those segments missing surviving long cadences."""

from timing import *


def get_series(x):
    a = x[x["mode"] == "slc"].copy()
    lc = x[x["mode"] == "llc"].copy()
    lt = lc.t.values
    t = a.t.values
    j = lt.searchsorted(t).clip(1, len(lt) - 1)
    nearest = np.minimum(np.abs(t - lt[j]), np.abs(t - lt[j - 1]))
    a["outside"] = nearest > 0.52 * np.median(lc.step)
    return a


def score(z, k, midpoints, off):
    p, e, h, _ = clocks[k]
    if off:
        m = allow(z.t.values, what="ABCbcd")
    else:
        m = allow(z.t.values, k)
    t = z.t.values[m]
    step = np.median(z.step)
    sigma = np.median(z.sigma)
    y = z[["y", "a"]].values[m]
    missing = z.outside.values[m]
    results = []
    for center in midpoints:
        lo, hi = t.searchsorted([center - h * 1.75, center + h * 1.75])
        dt = t[lo:hi] - center
        if min(np.sum(dt < -0.75 * h), np.sum(dt > 0.75 * h)) < 0.25 * h / step:
            continue
        tr = pulse(dt, h, step)
        if tr @ tr < 3:
            continue
        out = tr * missing[lo:hi]
        if out @ out < 3:
            continue
        w = coeff(dt / h, out)
        other = tr - out
        if other @ other < 3:
            continue
        shared = coeff(dt / h, other)
        val, alt = w @ y[lo:hi]
        overlap, raw = shared @ y[lo:hi]
        results.append(
            (
                center,
                val,
                alt,
                sigma * np.linalg.norm(w),
                out @ out,
                overlap,
                raw,
                sigma * np.linalg.norm(shared),
            )
        )
    return np.array(results)


def main():
    sc = get_series(pd.read_pickle(C / "photometry.pkl"))
    rng = np.random.default_rng(795941)
    reps = 16384
    records = []
    summary = []
    for k, (p, e, h, depth) in clocks.items():
        sample = []
        for q, z in sc.groupby("group"):
            centers = e + p * np.unique(np.rint((z.t.values - e) / p))
            target = score(z, k, centers, False)
            if len(target) == 0:
                continue
            off = score(z, k, np.arange(z.t.min(), z.t.max(), h * 0.10), True)
            for row in target:
                mid, val, alt, sig, eff, overlap, raw, sig2 = row
                # Keep the same acquisition quarter. Evaluate like-for-like missing-count and overlap windows.
                match = (
                    (off[:, 4] > eff * 0.65)
                    & (off[:, 4] < eff * 1.55)
                    & (off[:, 7] > 0.7 * sig2)
                    & (off[:, 7] < sig2 * 1.5)
                )
                if match.sum() < 25:
                    order = np.argsort(
                        np.hypot(np.log(off[:, 4] / eff), np.log(off[:, 7] / sig2))
                    )
                    match[order[:25]] = True
                z0 = off[match]
                idx = rng.integers(0, len(z0), reps)
                draws = z0[idx]
                noise = draws[:, 1] * sig / draws[:, 3]
                shared_noise = draws[:, 5] * sig2 / draws[:, 7]
                sample.append((val, overlap, sig, noise, shared_noise))
                records.append(
                    dict(
                        signal=k,
                        q=q,
                        orbit=round((mid - e) / p),
                        center=mid,
                        eff=eff,
                        out=val,
                        shared=overlap,
                        se=sig,
                        off=len(z0),
                        null_mean=noise.mean(),
                        null_sd=noise.std(),
                        null_mad=mad(noise),
                        null_shared_corr=np.corrcoef(noise, shared_noise)[0, 1],
                    )
                )
        data = np.array([v[0:3] for v in sample])
        w = data[:, 2] ** -2
        w /= w.sum()
        obs = w @ data[:, :2]
        null = sum(value[3] * w[i] for i, value in enumerate(sample))
        common = sum(value[4] * w[i] for i, value in enumerate(sample))
        for name, mu, sim, prediction in [
            ("omitted", obs[0], null, depth),
            ("omitted_minus_shared", obs[0] - obs[1], null - common, 0),
        ]:
            lower = (1 + np.sum(sim <= mu - prediction)) / (1 + reps)
            summary.append(
                dict(
                    signal=k,
                    subset=name,
                    events=len(sample),
                    mean=mu,
                    model=prediction,
                    off_mean=sim.mean(),
                    off_sd=sim.std(),
                    mad=mad(sim),
                    left_tail=lower,
                    upper95=mu - np.quantile(sim, 0.05),
                    reps=reps,
                )
            )
    for name, table in [("sc_matched", records), ("sc_test", summary)]:
        pd.DataFrame(table).to_csv(
            D / (name + ".csv"), index=False, float_format="%.10g"
        )


if __name__ == "__main__":
    main()
