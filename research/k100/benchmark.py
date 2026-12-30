"""Control subtraction and a pixel-level injection audit of the wing discrepancy."""

from column import *
from scan import products
from acquire import search


def trial():
    times = []
    known = pd.read_csv("real_transits.csv")
    observed = known.loc[known.name == "Q4 event"].iloc[0]
    epochs = pd.read_csv("jumps.csv").query("name=='large_step'").copy()
    epochs["ratio"] = epochs.wing / epochs.total
    frac = float(epochs.ratio.median())
    print("step fraction", frac)
    sc = []
    for f in [
        CACHE / "pixels.fits.gz",
        *sorted(CACHE.glob("kplr006521045-*_lpd-targ.fits.gz")),
    ]:
        t, z, pt, wheel, quarter, ch, col, sat = extract(f)
        v = veto(t)
        for e in np.arange(t[0] + 0.8, t[-1] - 0.8, 0.26):
            if abs(e - T) < 1.35:
                continue
            i = np.arange(*np.searchsorted(t, [e - 0.77, e + 0.77]))
            i = i[v[i]]
            if len(i) < 47:
                continue
            x = t[i] - e
            b = profile(t[i], e, H, DT, 0.018)
            if b.sum() < 0.82 * H / DT:
                continue
            U = np.column_stack([np.ones(len(x)), x, x * x, pt[i]])
            u = b - U @ np.linalg.lstsq(U, b, rcond=None)[0]
            if u @ u < 0.09 * b.sum():
                continue
            for name, ff in [("pure", 1 - sat), ("step", frac), ("column", 0)]:
                # Add a fixed model loss to the measured pixel sums. No synthetic noise added.
                D = 310 * profile(t[i], e + 0.004, H, DT, 0.023)
                m = z[i, :2] - D[:, None] * np.array([1, ff])
                a, w = -(u @ m) / (u @ u)
                r = w - (1 - sat) * a
                est = (w - frac * a) / (1 - sat - frac)
                times.append([quarter, name, e, 1 - sat, a, w, r, est])
    d = pd.DataFrame(times, columns="quarter mode epoch f D W mismatch host".split())
    d.to_csv(CACHE / "draws.csv", index=False)
    stats = []
    for phase, g in [
        ("Q4", d[d.quarter == 4]),
        ("all", d),
        ("other", d[d.quarter != 4]),
    ]:
        for mode, x in g.groupby("mode"):
            stats.append(
                [
                    phase,
                    mode,
                    len(x),
                    np.sum(x.mismatch <= observed.residual),
                    np.sum(x.mismatch <= -60),
                    np.median(x.mismatch),
                    medstd(x.mismatch),
                    *np.quantile(x.host, [0.025, 0.16, 0.5, 0.84, 0.975]),
                ]
            )
    pd.DataFrame(
        stats,
        columns="sample mode n n_lower n_below60 median_R sigma_R host025 host16 host50 host84 host975".split(),
    ).to_csv("injection.csv", index=False, float_format="%.8g")
    print(pd.read_csv("injection.csv").to_string(index=False))
    # Invert assuming a fixed nonstellar fraction inferred from the earlier drop.
    rows = []
    for f in np.r_[0.0, epochs.ratio.values, frac]:
        h = (observed.wing - f * observed.total) / (observed.wingfrac - f)
        rows.append([f, h, observed.total - h])
    pd.DataFrame(
        rows, columns="response implied_stellar_ppm remaining_ppm".split()
    ).to_csv("mixture.csv", index=False, float_format="%.8g")


def field():
    out = []
    archive = pd.concat(
        [pd.read_csv(q) for q in Path("../longtransits").glob("files_*.csv")]
    )
    archive = archive[archive.file.str.endswith("2010078095331_llc.fits")]
    new = pd.read_csv("field.csv")
    new = new[
        new.file.str.endswith("2010078095331_llc.fits") & (new.sha256 != "failed")
    ]
    for name in sorted(set(archive.file) | set(new.file)):
        f = search(name) if search(name).exists() else CACHE / name
        if not f.exists():
            continue
        with fits.open(f) as h:
            d = h[1].data
            t = d["TIME"] - d["TIMECORR"]
            y = d["SAP_FLUX"].astype(float)
            i = np.isfinite(t + y) & ((d["SAP_QUALITY"] & ~8320) == 0)
            t, y = t[i], y[i]
            ch = h[0].header["CHANNEL"]
            k = h[0].header["KEPLERID"]
            stamp = 389.319 - np.nanmedian(
                d["TIMECORR"][abs(d["TIME"] - 389.319) < 0.8]
            )
            x = t - stamp
            m = abs(x) < 0.77
            if m.sum() < 45:
                continue
            b = profile(t[m], stamp, H, DT, 0.018)
            X = np.column_stack([np.ones(m.sum()), x[m], x[m] ** 2, -b])
            if b.sum() < 0.8 * H / DT:
                continue
            flux = (y[m] / np.median(y[m]) - 1) * 1e6
            z = np.linalg.lstsq(X, flux, rcond=None)[0]
            sd = medstd(flux - X @ z) * np.sqrt(np.linalg.pinv(X.T @ X)[-1, -1])
            l = abs(x + 4.09) < 0.18
            p = x[l] + 4.09
            if len(p) >= 8:
                A = np.column_stack([np.ones(len(p)), p, -(p > 0).astype(float)])
                amp = np.linalg.lstsq(
                    A, 1e6 * (y[l] / np.median(y[l]) - 1), rcond=None
                )[0][-1]
            else:
                amp = np.nan
            out.append([k, ch, m.sum(), z[-1], sd, amp])
    pd.DataFrame(
        out, columns="kic channel n event_ppm white_err step_ppm".split()
    ).to_csv("field_test.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    trial()
    field()
