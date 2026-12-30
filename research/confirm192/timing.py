"""Fixed ephemerides, uniform phase slides and fixed-template injection response."""

from photometry import *
from scipy.special import roots_hermitenorm
from collections import namedtuple
from time import monotonic

Segment = namedtuple("Segment", "mode q t data sigma step")
deletions = pd.read_csv(D / "../newplanets/delete192.csv")
jack = {k: z[["period", "epoch"]].values for k, z in deletions.groupby("trial")}


def timing_error(target, n):
    if target not in jack:
        return 0.0
    j = jack[target]
    return np.std(j[:, 1] + n * j[:, 0]) * np.sqrt(len(j) - 1)


def pulse(dt, h, step):
    """Exact integration of flat-depth trapezoid, 5% ingress, duration h, mid-time offset dt."""
    x = np.abs(dt) / h
    e = step / (2 * h)

    def anti(x):
        tail = np.maximum(0.5 - x, 0.0)
        return np.where(tail < 0.05, tail**2 / 0.1, tail - 0.025)

    return (anti(x - e) - anti(x + e)) / (2 * e)


def coeff(x, template):
    # x is time offset in durations. Positive loss from an ordinary local time trend.
    out = np.abs(x) > 0.75
    j = x[out]
    if len(j) < 3:
        return
    w = template / (template @ template)
    den = np.sum((j - j.mean()) ** 2)
    if den < 1e-8:
        return
    c = -w
    c[out] += w.sum() / len(j) + (w @ x - j.mean() * w.sum()) * (j - j.mean()) / den
    return c


def segment(mode, q, df, target):
    ok = allow(df.t.values, target)
    z = df[ok]
    return Segment(
        mode,
        q,
        z.t.values,
        z[["y", "a"]].values,
        float(df.sigma.median()),
        float(df.step.median()),
    )


def epochs(segment, target, phase=0.0, details=False, unc=False):
    m, q, t, vals, scatter, step = segment
    p, e, h, d = clocks[target]
    e = e + phase * p
    if len(t) == 0:
        return
    for n in range(
        int(np.ceil((t[0] - 1.75 * h - e) / p)),
        int(np.floor((t[-1] + 1.75 * h - e) / p)) + 1,
    ):
        center = n * p + e
        lo = t.searchsorted(center - 1.75 * h)
        hi = t.searchsorted(center + 1.75 * h)
        dt = t[lo:hi] - center
        x = dt / h
        left = np.sum(x < -0.75)
        right = np.sum(x > 0.75)
        inside = np.sum(np.abs(x) < 0.5)
        valid = inside >= 0.4 * h / step and min(left, right) >= max(2, 0.25 * h / step)
        err = timing_error(target, n) if (details or unc) else 0
        if details:
            r = dict(
                mode=m,
                q=q,
                target=target,
                orbit=n,
                mid_bkjd=center,
                pred_hr=24 * err,
                left=left,
                right=right,
                inside=inside,
                keep=valid,
            )
        if valid:
            transit = pulse(dt, h, step)
            if unc and err > 0:
                nodes, weights = roots_hermitenorm(31)
                transit = pulse(dt[:, None] - nodes * err, h, step) @ (
                    weights / weights.sum()
                )
                transit[np.abs(x) > 0.75] = 0
            c = coeff(x, transit)
            depth, alt = c @ vals[lo:hi]
            se = scatter * np.linalg.norm(c)
            if details:
                r.update(depth=depth, alt_depth=alt, se=se)
            else:
                yield depth, alt, se
        if details:
            yield r


def combine(segments, target, phase=0.0, unc=False):
    arr = [r for seg in segments for r in epochs(seg, target, phase, unc=unc)]
    if not arr:
        return [0, np.nan, np.nan, np.nan]
    a, b, s = np.array(arr).T
    w = s**-2
    return [len(a), w @ a / w.sum(), w @ b / w.sum(), w.sum() ** -0.5]


def datasets(x):
    primary = x[
        (x["mode"] == "spoc") | ((x["mode"] == "cut") & ~x.group.isin([74, 75, 80, 82]))
    ]
    groups = {name: x[x["mode"] == name] for name in ("llc", "slc", "spoc", "cut")}
    groups["preferred"] = primary
    groups["new_tess"] = primary[primary.group != 82]
    groups["early_ffi"] = primary[primary["mode"] == "cut"]
    failed = (
        pd.read_csv(D / "../newplanets/followup.csv").query("sha256=='failed'").file
    )
    groups["new_sc"] = groups["slc"][groups["slc"].file.isin(failed)]
    return groups


def overlap(x):
    # Same cadence if its center falls in the LC exposure. Boundary SCs are counted separately.
    a = x[x["mode"] == "slc"]
    b = x[x["mode"] == "llc"]
    lt = b.t.values
    st = a.t.values
    ix = np.clip(lt.searchsorted(st), 1, len(lt) - 1)
    ix -= np.abs(st - lt[ix - 1]) < np.abs(st - lt[ix])
    shared = np.abs(st - lt[ix]) < 0.5 * np.median(b.step)
    out = []
    for k, (p, e, h, depth) in clocks.items():
        ok = allow(st, k)
        phase = (st - e + 0.5 * p) % p - 0.5 * p
        near = (np.abs(phase) < 0.5 * h) & ok
        out.append(
            dict(
                target=k,
                sc_total=len(st),
                sc_outside_kept_lc=np.sum(~shared),
                in_transit=near.sum(),
                in_transit_missing_lc=np.sum(near & ~shared),
                orbits_missing_lc=len(np.unique(np.rint((st[near & ~shared] - e) / p))),
            )
        )
    pd.DataFrame(out).to_csv(D / "overlap.csv", index=False)


def main():
    t0 = monotonic()
    x = pd.read_pickle(C / "photometry.pkl")
    overlap(x)
    sets = datasets(x)
    records = []
    totals = []
    recovery = []
    rng = np.random.default_rng(672857)
    ntrials = 1024
    for k, (p, e, h, d) in clocks.items():
        segments = {
            (m, q): segment(m, q, z, k) for (m, q), z in x.groupby(["mode", "group"])
        }
        for seg in segments.values():
            records.extend(epochs(seg, k, details=True))
        phase = rng.uniform(3 * h / p, 1 - 3 * h / p, ntrials)
        for name, z in sets.items():
            segs = [
                segments[m, q] for m, q in z[["mode", "group"]].drop_duplicates().values
            ]
            if name == "new_sc":
                segs = [
                    segment(m, q, v, k) for (m, q), v in z.groupby(["mode", "group"])
                ]
            n, d0, a, s = combine(segs, k)
            _, dsm, _, ssm = combine(segs, k, unc=True)
            row = dict(
                dataset=name,
                target=k,
                events=n,
                depth=d0,
                alt=a,
                white_se=s,
                smeared_depth=dsm,
                smeared_white_se=ssm,
            )
            totals.append(row)
            if name not in ["preferred", "new_tess", "cut", "slc", "llc"]:
                continue
            nreal = ntrials if name in ["preferred", "llc"] else 256
            arr = np.array([combine(segs, k, r) for r in phase[:nreal]])
            use = np.isfinite(arr[:, 1]) & (arr[:, 0] >= max(1, n * 0.5))
            null = arr[use, 1] / arr[use, 3]
            exceed = (np.sum(null >= d0 / s) + 1) / (1 + len(null))
            row.update(
                slides=use.sum(),
                noise_scale=mad(null),
                slide_sd=np.std(null, ddof=1),
                emp_se=s * mad(null),
                slide_p=exceed,
                one_sided95=d0 - s * np.quantile(null, 0.05),
            )
            if name == "preferred":
                # Additive imprints in extracted flux are exact by linearity. Same phases used at all depths.
                thresh = np.quantile(null, 0.99)
                for depth in (d, 300, 600, 1000, 2000):
                    z = (arr[use, 1] + depth) / arr[use, 3]
                    recovery.append(
                        dict(
                            target=k,
                            n=sum(use),
                            injected=depth,
                            threshold_p99=thresh,
                            power_p99=np.mean(z > thresh),
                            power_3mad=np.mean(z > 3 * mad(null)),
                        )
                    )
        print(k, round(monotonic() - t0, 1), flush=True)
    for name, table in [
        ("fixed_events", records),
        ("fixed_scores", totals),
        ("recovery", recovery),
    ]:
        pd.DataFrame(table).to_csv(
            D / (name + ".csv"), index=False, float_format="%.11g"
        )


if __name__ == "__main__":
    main()
