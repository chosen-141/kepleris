"""Test stellar modulation, pointing and simultaneous same-channel flux at KIC 9145984."""

from profile5984 import *
from controltest import extract
from astropy.io import fits
from scipy.ndimage import median_filter
from timing import pulse


def fit(X, Y, sel):
    center = np.median(X, axis=0)
    design = np.column_stack(
        [np.ones(len(X)), (X - center) / np.maximum(np.std(X[sel], axis=0), 1e-10)]
    )
    ok = sel.copy()
    for _ in range(3):
        coeff = np.linalg.lstsq(design[ok], Y[ok], rcond=1e-8)[0]
        resid = Y - design @ coeff
        mad = 1.4826 * np.median(np.abs(resid[sel] - np.median(resid[sel])))
        ok = sel & (np.abs(resid) < 5 * mad)
    return resid


def main():
    table = pd.concat(
        [pd.read_csv(p) for p in sorted((D / "inputs").glob("control*.csv"))]
    )
    rows = []
    powers = pd.read_csv(D / "activity5984.csv")
    significant = powers[powers["subset"] == "all"].head(6).period.values
    for r in table[table.kic == kid].itertuples():
        src = C / "nearby" / r.file
        _, q, channel, t, cad, v = extract(src)
        with fits.open(src) as hd:
            d = hd[1].data
            j = np.searchsorted(d["CADENCENO"], cad)
            assert np.all(d["CADENCENO"][j] == cad)
            x, y, bg = [
                d[k][j].astype(float) for k in ["POS_CORR1", "POS_CORR2", "SAP_BKG"]
            ]
        controls = []
        for peer in table[
            (table.quarter == q) & (table.channel == channel) & (table.kic != kid)
        ].itertuples():
            _, _, _, _, c, pix = extract(C / "nearby" / peer.file)
            idx = c.searchsorted(cad).clip(0, len(c) - 1)
            residual = pix[:, 0] - median_filter(pix[:, 0], 73)
            controls.append(np.where(c[idx] == cad, residual[idx], np.nan))
        support = np.sum(np.isfinite(controls), axis=0)
        with np.errstate(all="ignore"):
            common = np.nanmedian(controls, axis=0)
        good = (support >= max(5, 0.4 * len(controls))) & np.isfinite(
            x + y + bg + common
        )
        m = np.abs((t - epoch + 0.5 * period) % period - 0.5 * period) > 0.35
        good_fit = good & m
        tt = t - np.median(t)
        phi = 2 * np.pi * tt[:, None] / np.r_[significant, period * 0.5, period]
        activity = np.column_stack([tt, tt**2, np.cos(phi), np.sin(phi)])
        pointing = np.column_stack([x, y, x**2, y**2, x * y, bg, common])
        # Fixed out-of-window regressions. No per-event coefficient tuning.
        arrays = [
            v[:, 0],
            v[:, 1],
            common,
            fit(activity, v[:, 0], good_fit),
            fit(pointing, v[:, 0], good_fit),
            fit(pointing, v[:, 1], good_fit),
            fit(np.column_stack([pointing, activity]), v[:, 0], good_fit),
        ]
        data = np.column_stack(arrays)
        for cycle in np.unique(np.rint((t - epoch) / period).astype(int)):
            dt = t - epoch - cycle * period
            u = (np.abs(dt) < 0.6) & good
            if (
                min(np.sum(dt[u] < -0.16), np.sum(dt[u] > 0.16)) < 2
                or np.sum(np.abs(dt[u]) < 0.5 * duration) < 1
            ):
                continue
            design = np.column_stack(
                [np.ones(u.sum()), dt[u], -pulse(dt[u], duration, step)]
            )
            w = np.linalg.pinv(design)[-1]
            a = w @ data[u]
            rows.append(
                dict(
                    q=q,
                    n=cycle,
                    other_stars=len(controls),
                    min_support=support[u].min(),
                    white=deltas(v[:, 0]) * np.linalg.norm(w),
                    raw=a[0],
                    sap=a[1],
                    common=a[2],
                    activity=a[3],
                    pointing=a[4],
                    pointing_sap=a[5],
                    combined=a[6],
                )
            )
    z = pd.DataFrame(rows)
    z.to_csv(D / "filtered_events5984.csv", index=False, float_format="%.9g")
    out = []
    for label in [
        "raw",
        "sap",
        "common",
        "activity",
        "pointing",
        "pointing_sap",
        "combined",
    ]:
        w = z.white.values**-2
        obs = z[label].values
        depth = np.average(obs, weights=w)
        jk = [np.average(obs[z.q != q], weights=w[z.q != q]) for q in z.q.unique()]
        out.append(
            dict(
                model=label,
                n=len(z),
                depth=depth,
                jackknife=np.std(jk) * np.sqrt(len(jk) - 1),
                positive=np.sum(obs > 0),
                omit_low=min(jk),
                omit_high=max(jk),
            )
        )
    print(pd.DataFrame(out).round(2).to_string(index=False))
    pd.DataFrame(out).to_csv(D / "filtered5984.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    main()
