"""High cadence shape and recurrence tests for the Q4 signal."""

from get import *
from astropy.io import fits
from scipy.optimize import least_squares
from scipy.ndimage import maximum_filter1d
from scan import DT, medstd

kid = 6521045
K = pd.read_csv(PRE / "koi.csv", low_memory=False).query("kepid==6521045")
t0 = 389.3235
step = DT / 30


def veto(t):
    out = np.ones(t.shape, bool)
    for k in K.itertuples():
        p = k.koi_period
        out &= abs((t - k.koi_time0bk + 0.5 * p) % p - 0.5 * p) > k.koi_duration / 24
    return out


def read(f):
    with fits.open(f) as h:
        d = h[1].data
        t, y, p, q = [
            d[c].astype(float)
            for c in ("TIME", "SAP_FLUX", "PDCSAP_FLUX", "SAP_QUALITY")
        ]
        return (
            t,
            1e6 * (y / np.nanmedian(y) - 1),
            1e6 * (p / np.nanmedian(p) - 1),
            q.astype(int),
        )


def ramp(x, w):
    # Average a clipped linear ramp over integration width step, in minutes.
    s = step * 1440
    u = x + w * 0.5

    def integ(v):
        return np.where(v > w, v - w / 2, np.maximum(v, 0) ** 2 / (2 * w))

    return (integ(u + s / 2) - integ(u - s / 2)) / s


def fit(t, y, width=None):
    def mod(a, x):
        d, e, b1, b2, w1, w2 = (*a, width, width) if width else a
        return (
            np.polynomial.polynomial.polyval(x, coef)
            - d * (ramp(1440 * (x + 0.3) - b1, w1) - ramp(1440 * (x - 0.3) - b2, w2))
            + e
        )

    # Independent quadratic baseline, optimized simultaneously.
    deg = 2
    coef = np.zeros(deg + 1)

    def model(a, x):
        coef[1:] = a[:deg]
        return mod(a[deg:], x)

    a = np.r_[0, 0, 300, np.median(y), 0, -10]
    lo = np.r_[-2e4, -2e4, 50, -2e4, -55, -55]
    hi = np.r_[2e4, 2e4, 850, 2e4, 55, 55]
    if not width:
        a = np.r_[a, 17.0, 17.0]
        lo = np.r_[lo, 0.25, 0.25]
        hi = np.r_[hi, 100.0, 100.0]
    z = least_squares(
        lambda b: model(b, t - t0) - y, a, bounds=(lo, hi), x_scale="jac", ftol=1e-8
    )
    dep, b, b1, b2, w1, w2 = (*z.x[deg:], width, width) if width else z.x[deg:]
    coeff = z.x[:deg]
    pred = model(z.x, t - t0)
    vals = [
        dep,
        t0 - 0.3 + b1 / 1440,
        t0 + 0.3 + b2 / 1440,
        w1,
        w2,
        ((pred - y) ** 2).sum(),
        b,
        coeff[0],
        coeff[1],
    ]
    return np.array(vals), pred


def local():
    t, s, p, q = read(CACHE / "short.fits")
    base = veto(t) & np.isfinite(s + p)
    rng = np.random.default_rng(9812)
    rows = []
    bs = []
    keys = "depth_ppm ingress_bkjd egress_bkjd in_min out_min rss constant linear quadratic".split()
    for label, y in [("sap", s), ("pdc", p)]:
        for qual in [0, 8320]:
            for window in [0.59, 0.77, 1.02, 1.28]:
                m = base & (abs(t - t0) < window) & ((q & ~qual) == 0)
                for w in [None, 1, 15, 30, 60, 90]:
                    z, pred = fit(t[m], y[m], w)
                    rows.append([label, qual, window, w or 0, m.sum(), *z])
                    if label == "sap" and w is None and qual == 8320 and window == 0.77:
                        raw = y[m] - pred
                        n = len(raw)
                        for i in range(400):
                            idx = (
                                rng.integers(n, size=(n // 30 + 1, 1)) + np.arange(30)
                            ) % n
                            zz, _ = fit(t[m], pred + raw[idx.ravel()[:n]])
                            bs.append(zz[:5])
                        x = t[m]
                        Y = y[m] - np.polynomial.polynomial.polyval(x - t0, z[6:])
                        model = pred - np.polynomial.polynomial.polyval(x - t0, z[6:])
                        pd.DataFrame(dict(t=x, y=Y, model=model)).groupby(
                            np.floor((x - t0) * 144)
                        ).mean().to_csv("sc10.csv", index=False, float_format="%.7f")
    out = pd.DataFrame(
        rows, columns=["flux", "include_bits", "window", "fixed_min", "n", *keys]
    )
    out.to_csv("edge.csv", index=False, float_format="%.9g")
    b = pd.DataFrame(bs, columns=keys[:5])
    b["Hmid_h"] = 24 * (b.egress_bkjd - b.ingress_bkjd)
    b["t0"] = 0.5 * (b.egress_bkjd + b.ingress_bkjd)
    b.to_csv("bootstrap.csv", index=False, float_format="%.9g")
    print(b.quantile([0.025, 0.16, 0.5, 0.84, 0.975]).T)
    print(
        out.query("flux=='sap' and window==0.77 and include_bits==8320").to_string(
            index=False
        )
    )


def contrast(y, m, k=58, g=9):
    # Difference between neighboring windows around each putative edge.
    a = np.r_[0, np.cumsum(np.where(m, y, 0))]
    n = np.r_[0, np.cumsum(m)]
    x = np.arange(len(y))

    def v(x):
        i = x.clip(0, len(y))
        j = (x + k).clip(0, len(y))
        c = n[j] - n[i]
        return np.where(c >= 0.8 * k, (a[j] - a[i]) / np.maximum(1, c), np.nan)

    return v(x - k - g) - v(x + g)


def globaltest():
    rows = []
    peaks = []
    inj = []
    q4 = []
    rng = np.random.default_rng(143)
    files = [CACHE / n for n in ["short.fits", "month1.fits", "month3.fits"]] + sorted(
        CACHE.glob("kplr006521045-*_slc.fits")
    )
    for f in files:
        t, s, p, q = read(f)
        good = np.isfinite(t + p + s) & ((q & ~8320) == 0) & veto(t)
        ok = good & (abs(s - np.nanmedian(s)) < 4000) & (abs(p) < 4000)
        x = np.arange(len(t))
        interval = np.interp(x, x[np.isfinite(t)], t[np.isfinite(t)])
        a = contrast(s, ok)
        b = contrast(p, ok)
        lo, hi = np.rint(np.array([12, 17]) / 24 / step).astype(int)
        for sign in [1, -1]:
            l = np.minimum(sign * a, sign * b)
            r = np.minimum(-sign * a, -sign * b)
            rr = maximum_filter1d(np.nan_to_num(r, nan=-1e6), hi - lo + 1)
            left = np.minimum(l, rr[(x + lo + (hi - lo) // 2).clip(max=len(x) - 1)])
            left[x + hi >= len(x)] = np.nan
            left = np.nan_to_num(left, nan=-1e6)
            peak = (left == maximum_filter1d(left, 2 * hi + 1)) & (left > 0)
            ids = np.where(peak)[0]
            ids = ids[np.argsort(left[ids])[::-1]]
            unique = []
            for idx in ids:
                if any(abs(idx - i) < hi for i in unique):
                    continue
                unique.append(idx)
                if len(unique) == 4:
                    break
            ids = unique
            if f.name == "short.fits":
                iv = np.where(abs(interval - 389.02756) < 0.021)[0]
                jv = np.where(abs(interval - 389.61593) < 0.021)[0]
                q4.append(
                    [
                        sign,
                        np.nanmax(l[iv]),
                        np.nanmax(r[jv]),
                        min(np.nanmax(l[iv]), np.nanmax(r[jv])),
                    ]
                )
            rows.append(
                [
                    f.name,
                    sign,
                    len(t),
                    ok.sum(),
                    np.nanmin(t),
                    np.nanmax(t),
                    np.max(left),
                ]
            )
            for i in ids:
                j = i + lo + np.nanargmax(r[i + lo : i + hi + 1])
                peaks.append(
                    [
                        f.name,
                        sign,
                        interval[i],
                        interval[j],
                        left[i],
                        a[i],
                        b[i],
                        a[j],
                        b[j],
                    ]
                )
        # Inject into SAP/PDC arrays at fixed admissible windows in this month.
        for dep in [200, 300, 450]:
            for i in rng.integers(140, len(t) - hi - 140, size=10):
                j = i + int(round(0.59 / step))
                z = np.arange(i - 120, j + 121)
                if ok[i:j].mean() < 0.75 or abs(interval[i] - 389) < 1.0:
                    continue
                d = dep * (
                    ramp((interval[z] - interval[i]) * 1440, 16)
                    - ramp((interval[z] - interval[j]) * 1440, 16)
                )
                u = contrast(s[z] - d, ok[z])
                v = contrast(p[z] - d, ok[z])
                score = min(
                    np.max(np.nan_to_num(np.minimum(u, v)[100:141], nan=-1e6)),
                    np.max(np.nan_to_num(np.minimum(-u, -v)[-141:-100], nan=-1e6)),
                )
                inj.append([f.name, interval[i], dep, score])
    pd.DataFrame(q4, columns="sign ingress egress score".split()).to_csv(
        "scpair.csv", index=False, float_format="%.8f"
    )
    pd.DataFrame(
        rows, columns="file sign cadences eligible start end maximum".split()
    ).to_csv("scmonths.csv", index=False, float_format="%.8f")
    x = pd.DataFrame(
        peaks,
        columns="file sign ingress egress minimum_ppm sap_in pdc_in sap_out pdc_out".split(),
    ).sort_values("minimum_ppm", ascending=False)
    x.to_csv("scpeaks.csv", index=False, float_format="%.7f")
    print(x.head(10).to_string(index=False))
    pd.DataFrame(inj, columns="file start depth score".split()).to_csv(
        "scinj.csv", index=False, float_format="%.7f"
    )


if __name__ == "__main__":
    local()
    globaltest()
