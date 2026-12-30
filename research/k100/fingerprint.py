"""Check discontinuities against the large central-column step, controls, and injected signals."""

from column import *
from scipy.signal import find_peaks


def basis(f):
    with fits.open(CACHE / f) as h:
        d = h[1].data
        t = d["TIME"].astype(float)
        z = d["FLUX"].astype(float)
        raw = d["RAW_CNTS"].astype(float)
        a = (h[2].data & 2) > 0
        x, y = np.indices(a.shape)[::-1]
        cen = (x == 4) & a
        wing = (x != 4) & a
        keep = (d["QUALITY"] & ~8320) == 0
        pt = np.column_stack([d["POS_CORR1"], d["POS_CORR2"]]).astype(float)
        keep &= np.isfinite(z[:, a].sum(1) + t + pt.sum(1)) & (
            abs(pt).max(axis=1) < 0.25
        )
        total = z[:, a].sum(axis=1)
        F = np.nanmedian(total[keep])
        raw0 = np.nanmedian(raw[keep][:, a].sum(axis=1))
        delta = 1e6 * total / F
        R0 = np.column_stack(
            [
                delta,
                z[:, wing].sum(axis=1) / F * 1e6,
                z[:, cen].sum(axis=1) / F * 1e6,
                *[z[:, j, 4] / F * 1e6 for j in (1, 2, 3, 4)],
                1e6 * raw[:, a].sum(axis=1) / raw0,
                1e6 * raw[:, wing].sum(axis=1) / raw0,
                1e6 * raw[:, cen].sum(axis=1) / raw0,
                pt,
            ]
        )
        return t[keep], R0[keep]


features = "total wing central y1 y2 y3 y4 raw raw_wing raw_central dx dy".split()


def jump(t, z, e, span=0.084, gap=0.005):
    m = abs(t - e) < span
    m &= abs(t - e) > gap
    if min((t[m] < e).sum(), (t[m] > e).sum()) < 0.7 * span / (DT / 30):
        return
    x = t[m] - e
    u = (x > 0) * 1.0
    A = np.column_stack([np.ones(len(u)), x])
    r = u - A @ np.linalg.lstsq(A, u, rcond=None)[0]
    return -(r @ z[m]) / (r @ r)


def run():
    t, z = basis("spix.fits.gz")
    # Find the strongest negative step from the first day of the quarter's second month.
    centers = np.arange(384.6, 385.31, 0.0005)
    vals = [jump(t, z, e, 0.07, 0.001) for e in centers]
    e0 = centers[np.argmax([a[0] if a is not None else -1e9 for a in vals])]
    known = {"large_step": e0, "Q4_ingress": 389.02756, "Q4_egress": 389.61593}
    # Candidate edge locations from SC total light only. Restrict to a common time base.
    n = np.arange(140, len(t) - 140)
    out = []
    for step in [0.05, 0.08, 0.12, 0.17]:
        for tag, e in known.items():
            v = jump(t, z, e, step)
            if v is not None:
                out.append([tag, e, step, *v])
    for e in np.arange(t.min() + 0.15, t.max() - 0.15, 0.003):
        x = jump(t, z, e)
        if x is not None:
            out.append(["grid", e, 0.084, *x])
    data = pd.DataFrame(out, columns=["name", "epoch", "span", *features])
    data["residual"] = data.wing - 0.40125 * data.total
    print("breaks")
    print(data[data.name != "grid"].round(3).to_string(index=False))
    grid = data.query("name=='grid'").copy()
    grid = grid[np.isfinite(grid.total)]
    peak = []
    for name in ["total", "residual"]:
        for sign in [-1, 1]:
            times = []
            for r in grid.sort_values(name, ascending=sign < 0).itertuples():
                if any(abs(r.epoch - a) < 0.2 for a in times):
                    continue
                peak.append(
                    [name, sign, r.epoch, r.total, r.wing, r.central, r.residual]
                )
                times.append(r.epoch)
                if len(times) >= 12:
                    break
    pd.DataFrame(
        peak, columns="metric sign epoch total wing central residual".split()
    ).to_csv("sharpest.csv", index=False, float_format="%.9g")
    data[data.name != "grid"].to_csv("jumps.csv", index=False, float_format="%.9g")
    # Extract 15-minute averages to characterize the full recovery interval.
    v = t < 391.9
    series = pd.DataFrame(z[v], columns=features)
    series["t"] = t[v]
    series.groupby(np.floor(t[v] * 96)).mean().to_csv(
        "step_series.csv", index=False, float_format="%.9g"
    )
    # Project the entire SC pixel series onto two simultaneous templates.
    x = t - T
    rows = []
    for span in [0.62, 0.77, 1.06, 1.28]:
        m = (abs(x) < span) & veto(t)
        b = profile(t[m], T, H, DT / 30, 0.018)
        for reg in [False, True]:
            U = np.column_stack([np.ones(m.sum()), x[m], x[m] ** 2])
            if reg:
                U = np.column_stack([U, z[m, -2:]])
            a = b - U @ np.linalg.lstsq(U, b, rcond=None)[0]
            v = -a @ z[m] / (a @ a)
            rows.append([span, reg, *v])
    pd.DataFrame(rows, columns=["span", "reg", *features]).to_csv(
        "raw.csv", index=False, float_format="%.9g"
    )


if __name__ == "__main__":
    run()
