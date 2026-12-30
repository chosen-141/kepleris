"""Single-object aperture, alias, timing, waveform, activity and contamination audit."""

from follow_peaks import *
from astropy.timeseries import LombScargle
from scipy.optimize import minimize
from scipy.signal import find_peaks
from scipy.stats import chi2
from time import monotonic

kid = 9145984
period = 37.998
epoch = 134.20138675
duration = 10 * step


def curve(machine, X, p=period, e=epoch, h=duration, grid=2048):
    phase = np.arange(grid) / grid
    n = np.arange(-1, 42)
    times = (e + phase[None, :] * p + n[:, None] * p).ravel()
    a, b = machine.matched(X, np.ascontiguousarray(times), h)
    a = a.reshape(-1, grid)
    b = b.reshape(-1, grid)
    total = a.sum(0)
    norm = b.sum(0)
    score = total / np.sqrt(norm)
    off = np.minimum(phase, 1 - phase) * p > 0.75
    robust = 1.4826 * np.median(np.abs(score[off] - np.median(score[off])))
    scale = score[off].std()
    return pd.DataFrame(
        dict(
            phase=phase,
            n=(b > 0).sum(0),
            depth=total / norm,
            white=1 / np.sqrt(norm),
            phase_se=scale / np.sqrt(norm),
            phase_score=(score - np.median(score[off])) / scale,
            robust_score=(score - np.median(score[off])) / robust,
        )
    )


def summarize_phase(machine, X):
    table = curve(machine, X)
    rows = []
    for label, frac in [
        ("primary", 0),
        ("opposite", 0.5),
        ("quarter", 0.25),
        ("three_quarters", 0.75),
        ("third", 1 / 3),
        ("two_thirds", 2 / 3),
    ]:
        c = (
            table.iloc[0]
            if frac == 0
            else curve(machine, X, e=epoch + frac * period, grid=256).iloc[0]
        )
        rows.append(dict(test=label, **{**c.to_dict(), "phase": frac}))
    eligible = table[
        (table.phase * period > 0.75) & ((1 - table.phase) * period > 0.75)
    ]
    for label, idx in [
        ("largest_other_dip", eligible.phase_score.idxmax()),
        ("largest_other_rise", eligible.phase_score.idxmin()),
    ]:
        rows.append(dict(test=label, **table.loc[idx].to_dict()))
    pd.DataFrame(rows).to_csv(D / "aliases5984.csv", index=False, float_format="%.10g")
    table.iloc[::4].to_csv(D / "phases5984.csv", index=False, float_format="%.9g")


def velocity(machine, X, period, epoch, h):
    mid = epoch + 19 * period

    def evaluate(delta, full=False):
        dt, dp, dh = delta
        p = period + dp / 1440
        e = mid + dt / 24 - 19 * p
        span = h + dh / 24
        count, depth, score = machine.at(X, p, e, span)
        if full:
            return p, e, span * 24, count, depth, score
        return -score

    best = None
    for width in [2.2, 3.75, 4.90, 6.5]:
        opt = minimize(
            evaluate,
            [0, 0, width - h * 24],
            method="Nelder-Mead",
            bounds=[(-2, 2), (-4, 4), (1 - h * 24, 9 - h * 24)],
            options={
                "maxiter": 140,
                "xatol": 0.0003,
                "fatol": 1e-6,
                "initial_simplex": np.array(
                    [
                        [0.0, 0.0, 0.0],
                        [0.20, 0.0, 0.0],
                        [0.0, 0.7, 0.0],
                        [0.0, 0.0, 0.35],
                    ]
                )
                + np.array([0.0, 0.0, width - h * 24]),
            },
        )
        if best is None or opt.fun < best.fun:
            best = opt
    return evaluate(best.x, True)


def profile(machine, series):
    t, y, s, a, q = series
    results = []
    for subset, mask in [
        ("all", np.full(len(t), True)),
        ("early", q <= 8),
        ("late", q > 8),
    ] + [(f"omit_{i}", q != i) for i in range(1, 18)]:
        X = tuple(v[mask] for v in (t, y, s))
        p, e, h, n, depth, score = velocity(machine, X, period, epoch, duration)
        held = heldscore = np.nan
        if subset in ["early", "late"]:
            _, held, heldscore = machine.at(
                tuple(v[~mask] for v in (t, y, s)), p, e, h / 24
            )
        results.append(
            dict(
                subset=subset,
                period=p,
                epoch=e,
                hours=h,
                n=n,
                depth=depth,
                white_score=score,
                opposite_half_depth=held,
                opposite_half_score=heldscore,
            )
        )
    estimates = pd.DataFrame(results)
    estimates.to_csv(D / "profile5984.csv", index=False, float_format="%.12g")
    print(estimates.head(3).round(5).to_string(index=False))
    print(
        "JK", estimates.iloc[3:][["period", "epoch", "hours", "depth"]].std(ddof=0) * 4
    )
    widths = []
    for h in np.arange(1.0, 10.1, 0.25):
        for tag, v in [("corrected", y), ("aperture", a)]:
            n, d, score = machine.at((t, v, s), period, epoch, h / 24)
            widths.append(dict(source=tag, hours=h, n=n, depth=d, score=score))
    pd.DataFrame(widths).to_csv(D / "width5984.csv", index=False, float_format="%.9g")


def waveform(series):
    t, y, s, a, q = series
    windows = []
    for n in range(-1, 42):
        dt = t - epoch - n * period
        u = np.abs(dt) < 0.64
        out = u & (np.abs(dt) > 0.75 * duration)
        if (
            min(np.sum(out & (dt < 0)), np.sum(out & (dt > 0))) < 4
            or np.sum(np.abs(dt) < duration * 0.5) < 3
        ):
            continue
        X = np.column_stack([np.ones(len(dt)), dt])
        values = np.column_stack([y, a])
        b = np.linalg.lstsq(X[out], values[out], rcond=None)[0]
        data = X[u] @ b - values[u]
        windows.append(
            pd.DataFrame(
                dict(
                    orbit=n,
                    quarter=q[u],
                    hr=dt[u] * 24,
                    loss=data[:, 0],
                    sap=data[:, 1],
                    invvar=1 / s[u] ** 2,
                )
            )
        )
    all_data = pd.concat(windows)
    events = []
    for index, z in all_data.groupby(np.rint(all_data.hr * 2)):
        if abs(index) > 28:
            continue
        w = z.invvar.values / z.invvar.sum()
        v = z.loss.values
        phase = w @ v
        se = np.linalg.norm(w * (v - phase)) * np.sqrt(len(z) / (len(z) - 1))
        events.append(
            dict(
                hours=index / 2,
                loss=phase,
                se=se,
                sap=w @ z.sap.values,
                orbits=z.orbit.nunique(),
                n=len(z),
            )
        )
    pd.DataFrame(events).to_csv(D / "fold5984.csv", index=False, float_format="%.9g")


def variability(series):
    t, y, s, a, q = series
    valid = np.abs((t - epoch + 0.5 * period) % period - 0.5 * period) > 0.35
    summary = []
    for group, m in [
        ("all", valid),
        ("early", valid & (q <= 8)),
        ("late", valid & (q > 8)),
    ]:
        time = t[m]
        data = y[m].copy()
        for i in np.unique(q[m]):
            u = q[m] == i
            x = (time[u] - np.mean(time[u])) / 45
            data[u] -= np.polyval(np.polyfit(x, data[u], 2), x)
        L = LombScargle(time, data, dy=s[m], fit_mean=True)
        freq = np.arange(1 / 80, 4, 1 / (5 * np.ptp(time)))
        power = L.power(freq, method="fast", assume_regular_frequency=True)
        idx = find_peaks(power, distance=10)[0]
        for rank, i in enumerate(idx[np.argsort(-power[idx])[:6]]):
            coeff = L.model_parameters(freq[i])
            summary.append(
                dict(
                    subset=group,
                    peak="peak" + str(rank + 1),
                    period=1 / freq[i],
                    power=power[i],
                    amp=np.linalg.norm(coeff[-2:]),
                    higher_grid=np.mean(power >= power[i]),
                )
            )
        for factor in [2.0, 1.0, 0.5, 1 / 3, 0.25]:
            f = 1 / (factor * period)
            coeff = L.model_parameters(f)
            height = L.power(f)
            summary.append(
                dict(
                    subset=group,
                    peak=f"{factor:.4g}P",
                    period=1 / f,
                    power=height,
                    amp=np.linalg.norm(coeff[-2:]),
                    higher_grid=np.mean(power >= height),
                )
            )
    pd.DataFrame(summary).to_csv(
        D / "activity5984.csv", index=False, float_format="%.9g"
    )


def sky():
    v = pd.read_csv(C / "gaia_field", sep="\t", comment="#", dtype=str).iloc[2:].copy()
    star = pd.read_csv(D / "controls.csv").set_index("kepid").loc[kid]
    v["offset_as"] = 3600 * np.hypot(
        (v.RA_ICRS.astype(float) - star.ra) * np.cos(np.deg2rad(star.dec)),
        v.DE_ICRS.astype(float) - star.dec,
    )
    v = v.sort_values("offset_as").head(12)
    v.to_csv(D / "gaia5984.csv", index=False, float_format="%.9g")


def main():
    machine = Search(C)
    files = pd.concat(
        [pd.read_csv(p) for p in sorted((D / "inputs").glob("control*.csv"))]
    )
    series = raw(kid, files)
    sky()
    summarize_phase(machine, tuple(series[:3]))
    waveform(series)
    variability(series)
    profile(machine, series)


if __name__ == "__main__":
    main()
