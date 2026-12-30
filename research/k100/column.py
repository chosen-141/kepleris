"""Search for and benchmark central-column anomalies versus ordinary transit signals."""

from edge import *
from spatial import profile, T, H
from scipy.ndimage import median_filter
from scipy.signal import find_peaks


def extract(f):
    with fits.open(f) as h:
        d = h[1].data
        t = d["TIME"].astype(float)
        a = (h[2].data & 2) > 0
        quarter = h[0].header["QUARTER"]
        ch = h[0].header["CHANNEL"]
        x, y = np.indices(a.shape)[::-1]
        P = d["FLUX"].astype(float)
        good = (d["QUALITY"] & ~8320) == 0
        pt = np.column_stack([d[n] for n in ["POS_CORR1", "POS_CORR2"]]).astype(float)
        quality = d["QUALITY"]
        i = (
            good
            & np.isfinite(t + pt.sum(axis=1) + P[:, a].sum(axis=1))
            & (abs(pt).max(axis=1) < 0.25)
        )
        w = np.nanmedian(P[i][:, a], axis=0)
        col = x[a][np.argmax(w)]
        j = x[a] == col
        cen = P[:, a][:, j].sum(axis=1)
        wing = P[:, a][:, ~j].sum(axis=1)
        total = wing + cen
        companion = np.nansum(P[:, (x == col) & ~a], axis=1)
        sat = np.nanmedian(cen[i] / total[i])
        base = np.nanmedian(total[i])
        z = 1e6 * np.column_stack([total, wing, cen, companion]) / base
        ok = (np.abs(z[:, 0] - 1e6) < 4e4) & i
        wheel = t[(quality & 32) > 0]
        return t[ok], z[ok], pt[ok], wheel, quarter, ch, col, sat


def test(f):
    t, z, pt, wheel, quarter, ch, col, sat = extract(f)
    dt = DT
    v = veto(t)

    def fit(e, h=H, known=False, half=0.77, save=False):
        l, r = np.searchsorted(t, [e - half, e + half])
        i = np.arange(l, r)
        if not known:
            i = i[v[i]]
        if len(i) < half * 1.2 / dt:
            return
        phase = t[i] - e
        b = profile(t[i], e, h, dt, 0.018 if not known else 0.045)
        if b.sum() < 0.82 * h / dt:
            return
        D = np.column_stack([np.ones(len(i)), phase, phase**2, pt[i]])
        u = b - D @ np.linalg.lstsq(D, b, rcond=None)[0]
        if u @ u < b.sum() * 0.09:
            return
        dep = -(u @ z[i]) / (u @ u)
        if save:
            X = np.column_stack([D, -b])
            r = z[i] - D @ np.linalg.lstsq(X, z[i], rcond=None)[0][:-1]
            pd.DataFrame(
                np.column_stack([t[i], r, r[:, 1] - (1 - sat) * r[:, 0], b, pt[i]]),
                columns="t total wing central outside residual box x y".split(),
            ).to_csv("column_series.csv", index=False, float_format="%.8g")
        return [
            quarter,
            ch,
            col,
            e,
            1 - sat,
            *dep,
            dep[1] - (1 - sat) * dep[0],
            min(abs(e - wheel), default=np.nan),
        ]

    scans = []
    known = []
    masked = []
    for j in range(0, len(t), 3):
        a = fit(t[j])
        if a:
            scans.append(a)
    for a in K.itertuples():
        for e in np.arange(a.koi_time0bk, t.max(), a.koi_period):
            if e < t.min():
                continue
            r = fit(e, a.koi_duration / 24, True, 0.6)
            if r:
                known.append([a.kepler_name, *r])
    if quarter == 4:
        known.append(["Q4 event", *fit(T, save=True)])
        pd.DataFrame(
            np.column_stack([t, z[:, 0], z[:, 1], pt, v]),
            columns="t total wing dx dy valid".split(),
        ).to_csv(CACHE / "q4_series.csv", index=False)
    return scans, known


def run():
    files = [
        CACHE / "pixels.fits.gz",
        *sorted(CACHE.glob("kplr006521045-*_lpd-targ.fits.gz")),
    ]
    output = []
    check = []
    for f in files:
        s, k = test(f)
        output += s
        check += k
        print(f.name, len(s), flush=True)
    cols = "quarter channel column epoch wingfrac total wing central outside residual wheel_dist".split()
    ref = pd.DataFrame(check, columns=["name", *cols])
    out = pd.DataFrame(output, columns=cols).sort_values("epoch")
    rr = ref.loc[ref.name == "Q4 event"].iloc[0]
    noise = out[(abs(out.epoch - T) > 0.85)].copy()
    qrows = []
    largest = []
    for q, a in [(i, g) for i, g in noise.groupby("quarter")] + [(99, noise)]:
        width = medstd(a.residual)
        qrows.append(
            [
                q,
                len(a),
                width,
                a.residual.std(),
                np.median(a.residual),
                a.residual.min(),
                a.residual.max(),
                (a.residual <= rr.residual).sum(),
                ((a.total > rr.total) & (a.residual < rr.residual)).sum(),
            ]
        )
        for label, w in [
            ("negative", -a.residual),
            ("positive", a.residual),
            ("dip", a.total),
        ]:
            rank = w.sort_values(ascending=False)
            times = []
            for i in rank.index:
                row = a.loc[i]
                if any(abs(row.epoch - e) < 1 for e in times):
                    continue
                largest.append([q, label, *row.values])
                times.append(row.epoch)
                if len(times) == 4:
                    break
    pd.DataFrame(
        qrows, columns="quarter count robust_sd sd med min max n_lower n_joint".split()
    ).to_csv("column_test.csv", index=False, float_format="%.8g")
    pd.DataFrame(largest, columns=["pool", "kind", *cols]).to_csv(
        "column_peaks.csv", index=False, float_format="%.8g"
    )
    ref.to_csv("real_transits.csv", index=False, float_format="%.8g")
    print(
        ref.groupby("name")[["total", "wing", "residual"]].agg(["mean", "std", "size"])
    )
    print(pd.DataFrame(qrows).to_string(index=False))


if __name__ == "__main__":
    run()
