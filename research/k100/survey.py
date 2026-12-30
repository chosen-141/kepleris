"""Direct KIC cadence masks, actual alias tests, and per-sector TESS checks."""

import json
from astropy.io import fits
from astropy.wcs import WCS
from beyond import center
from get import *
from windows import constants, intervals
from extra import H
from scan import DT, medstd
from spatial import profile

paper = pd.read_csv("../longtransits/published.csv")


def read(k):
    rows = []
    for f in sorted(CACHE.glob(f"kplr{k:09d}-*_llc.fits")):
        with fits.open(f) as h:
            d = h[1].data
            rows.append(
                np.column_stack(
                    [d[n] for n in ["TIME", "SAP_FLUX", "PDCSAP_FLUX", "SAP_QUALITY"]]
                )
            )
    return np.concatenate(rows).T


def single(t, y, e, h, dt=DT, w=0.09):
    idx = (abs(t - e) < 1.5 * h) & np.isfinite(y)
    u = t[idx] - e
    z = profile(t[idx], e, h, dt, w)
    if len(u) < 0.9 * h / dt or (z < 0.01).sum() < 0.63 * h / dt or z @ z < 0.15:
        return
    x = y[idx].astype(float)
    f = np.median(x)
    x = (x / f - 1) * 1e6
    A = np.column_stack([np.ones_like(u), u, -z])
    b = np.linalg.lstsq(A, x, rcond=None)[0]
    s = medstd((x - A @ b))
    sd = s * np.sqrt(np.linalg.pinv(A.T @ A)[2, 2])
    return b[2], sd, z.sum(), s


def clock():
    defs = []
    gaps = []
    obs = []
    direct = []
    for k in H:
        t, s, p, q = read(k)
        e, h, err, dh = constants[k]
        h /= 24
        f = np.isfinite(t + p + s) & ((q.astype(int) & ~8320) == 0)
        a = t[f]
        assert np.all(np.diff(a) > 0)
        print(k, len(t), len(a))
        for c in H[k]:
            z = single(a, p[f], c, h)
            obs.append([k, c, h, *z])
        if k not in (4067925, 5005121):
            for per in [(H[k][1] - H[k][0]) / n for n in (1, 2, 3, 4)]:
                n = np.arange(-10, 10)
                others = e + per * n
                n = n[
                    (others > a.min() - h)
                    & (others < a.max() + h)
                    & (abs(others - e) > 1)
                    & (abs(others - H[k][1]) > 1)
                ]
                for j in n:
                    center = e + j * per
                    val = single(a, p[f], center, h)
                    direct.append(
                        [
                            k,
                            per,
                            j,
                            center,
                            np.sum(abs(a - center) < h / 2),
                            *(val or [np.nan] * 4),
                        ]
                    )
            continue
        for key, r in [
            ("center", 1e-10),
            ("contact", 0.5 * h),
            ("edge", 0.5 * (h + DT)),
        ]:
            # Compress the center-only mask modestly to avoid reporting cadence-scale gaps.
            if key == "center":
                r = 0.5 * DT * 1.01
            for l, b in intervals(a - e, r):
                gaps.append([k, key, l, b, b - l])
        for r in paper.query("kic==@k").itertuples():
            per = r.period
            n = np.arange(-5, 8)
            ce = e + n * per
            n = n[(n != 0) & (ce > a.min() - h) & (ce < a.max() + h)]
            for j in n:
                ce = e + j * per
                z = single(a, p[f], ce, h)
                b = single(a, s[f], ce, h)
                l = a[a < ce].max()
                u = a[a > ce].min()
                defs.append(
                    [
                        k,
                        per,
                        j,
                        ce,
                        l,
                        u,
                        (abs(a - ce) < (h + DT) / 2).sum(),
                        *(z or [np.nan] * 4),
                        (b[0] if b else np.nan),
                    ]
                )
    print("anchors", obs, "nominal", defs[:3])
    pd.DataFrame(
        defs,
        columns="kic period cycle epoch before after touching pdc_ppm white_error eq_cad scatter sap_ppm".split(),
    ).to_csv("aliases.csv", index=False, float_format="%.10g")
    pd.DataFrame(gaps, columns="kic criterion lo hi span".split()).to_csv(
        "windows.csv", index=False, float_format="%.11g"
    )
    pd.DataFrame(
        obs, columns="kic epoch duration depth white_err eq_cad scatter".split()
    ).to_csv("anchors.csv", index=False, float_format="%.9g")
    pd.DataFrame(
        direct,
        columns="kic period cycle epoch sampled depth white_err eq_cad scatter".split(),
    ).to_csv("doubles.csv", index=False, float_format="%.9g")
    return obs


def tess():
    rows = []
    models = []
    allscans = []
    for k, coords in center.items():
        for f in sorted(CACHE.glob(f"{k}s*.fits")):
            sector = int(f.stem.split("s")[-1])
            with fits.open(f) as h:
                d = h[1].data
                t = d["TIME"].astype(float) + 2167
                w = WCS(h[2].header, naxis=2)
                x, y = w.all_world2pix(*coords, 0)
                pix = d["FLUX"].astype(float)
                r, c = np.indices(pix.shape[1:])
                dd = np.hypot(c - x, r - y)
                ok = (
                    (d["QUALITY"] == 0)
                    & np.isfinite(t)
                    & np.isfinite(pix[:, dd < 1.8]).all(axis=1)
                )
                t, pix = t[ok], pix[ok]
                dt = np.median(np.diff(t))
                bgmed = np.nanmedian(pix, axis=0)
                chosen = (dd > 3) & (bgmed <= np.nanpercentile(bgmed[dd > 3], 22))
                bg = np.nanmedian(pix[:, chosen], axis=1)
                # TESS cutout centre position from astrometry, FFI counts in electrons per second.
                Y = [
                    (pix[:, dd < rad] - bg[:, None]).sum(axis=1)
                    for rad in [1.25, 1.8, 2.4]
                ]
                Y = np.stack(Y)
                rad = 1
                rr = ["KIC", k, "sector", sector, "n", len(t)]
                rows.append(
                    [
                        k,
                        sector,
                        x,
                        y,
                        t.min(),
                        t.max(),
                        len(t),
                        dt,
                        *np.nanmedian(Y, axis=1),
                        medstd(np.diff(Y[rad]))
                        * 1e6
                        / max(1, np.nanmedian(Y[rad]))
                        / np.sqrt(2),
                    ]
                )
                if k == 6521045:
                    e, h = 389.3217, 0.59
                else:
                    e, h = constants[k][:2]
                    h /= 24

                # Prevent large flares and isolated background excursions from driving the local baseline.
                def tidy(a):
                    m = np.nanmedian(a)
                    if m < 5:
                        return a * np.nan
                    return np.where(
                        abs(a - m) < 8 * medstd(a[np.isfinite(a)]), a, np.nan
                    )

                Y = np.array([tidy(a) for a in Y])
                n = 0
                for j in np.arange(t.min() + 1.25 * h, t.max() - 1.25 * h, 0.05):
                    y = single(t, Y[1], j, h, dt)
                    if y and y[2] > 0.83 * h / dt:
                        allscans.append([k, sector, j, *y])
                        n += 1
                periods = (
                    [(60.888588, 0)]
                    if k == 6521045
                    else list(paper.query("kic==@k")[["period", "radius_days"]].values)
                )
                for per, dr in periods:
                    n = round((np.median(t) - e) / per)
                    epoch = e + n * per
                    if t.min() - h <= epoch <= t.max() + h:
                        vals = [single(t, y, epoch, h, dt) for y in Y]
                        models.append(
                            [
                                k,
                                sector,
                                per,
                                n,
                                epoch - 2167,
                                n * dr,
                                *[
                                    (v[i] if v else np.nan)
                                    for v in vals
                                    for i in [0, 1, 2]
                                ],
                            ]
                        )
                print(*rr, flush=True)
    out = pd.DataFrame(
        allscans, columns="kic sector t depth error eq_cad noise".split()
    )
    summary = out.groupby(["kic", "sector"]).agg(
        n=("t", "size"),
        med=("depth", "median"),
        sd=("depth", "std"),
        robust=("depth", medstd),
        lo=("depth", "min"),
        hi=("depth", "max"),
    )
    summary.to_csv("tess_control.csv", float_format="%.8g")
    out.to_csv(CACHE / "tess_grid.csv", index=False)
    tab = pd.DataFrame(
        rows,
        columns="kic sector x y bkjd_start bkjd_end cadences dt flux125 flux180 flux240 diff_noise".split(),
    )
    tab.to_csv("tess.csv", index=False, float_format="%.9g")
    pd.DataFrame(
        models,
        columns="kic sector p cycle btjd dr depth125 err125 n125 depth180 err180 n180 depth240 err240 n240".split(),
    ).to_csv("tess_alias.csv", index=False, float_format="%.9g")
    print(models)


if __name__ == "__main__":
    clock()
    tess()
