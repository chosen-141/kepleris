"""Build a uniform, quality-zero, non-duplicated extraction for fixed-clock tests."""

import warnings
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import median_filter
from data import C, D

clocks = {}
for r in (
    pd.read_csv(D / "../newplanets/fits192.csv").query('fit=="profile"').itertuples()
):
    clocks[r.signal] = (r.days, r.epoch, r.hours / 24, r.depth)
for r in pd.read_csv(D / "../k192/known.csv").itertuples():
    clocks[r.kepler_name[-1]] = (
        r.koi_period,
        r.koi_time0bk,
        r.koi_duration / 24,
        r.koi_depth,
    )


def allow(time, exclude="", what="bcd", margin=1.05):
    mask = np.ones(len(time), bool)
    for k in what:
        if k == exclude:
            continue
        p, e, h, _ = clocks[k]
        mask &= np.abs((time - e + 0.5 * p) % p - 0.5 * p) > margin * h
    return mask


def mad(y, axis=0):
    return 1.4826 * np.median(np.abs(y - np.median(y, axis=axis)), axis=axis)


def deltas(y):
    return mad(np.diff(y, axis=0)) / np.sqrt(2)


def ffi(h, r, t, u, step):
    w = WCS(h[2].header)
    x, y = w.all_world2pix(287.91791, 45.592869, 0)
    f = h[1].data["FLUX"][u].astype(float)
    m = np.median(f, axis=0)
    r.update(
        x=float(x), y=float(y), peak=m.max(), center=m[round(float(y)), round(float(x))]
    )
    if m.max() < 1:
        r["status"] = "overscan"
        return None
    Y, X = np.indices(m.shape)
    d = np.hypot(X - x, Y - y)
    controls = f[:, d > 3]
    faint = np.median(controls, axis=0) < np.percentile(controls, 40)
    sky = np.median(controls[:, faint], axis=1)
    bg = controls - sky[:, None]
    bg = bg - np.median(bg, axis=0)
    # Disallow positive-target contamination of trained coefficients.
    train = allow(t, what="ABCbcd", margin=1.75)
    bg = np.clip(bg / np.maximum(mad(bg), 0.001), -6, 6)
    _, eigvec = np.linalg.eigh(bg[train].T @ bg[train])
    sky1 = (sky - np.median(sky)) / mad(sky)
    basis = np.column_stack([np.ones(len(f)), sky1, sky1**2, bg @ eigvec[:, -6:]])
    primary = (d <= 1.30).astype(float)
    alt = np.exp(-0.5 * (d / 0.72) ** 2)
    r["npix"] = primary.sum()
    z = []
    for weight in (primary, alt):
        src = f.reshape(len(t), -1) @ weight.ravel() - sky * weight.sum()
        trend = src - np.median(src)
        clean = train.copy()
        for _ in range(4):
            coef = np.linalg.lstsq(basis[clean], trend[clean], rcond=None)[0]
            resid = trend - basis @ coef
            clean = train & (np.abs(resid) < 4 * mad(resid))
        if weight is primary:
            r["flux_e_s"] = np.median(src)
        z.append(1e6 * resid / np.median(src))
    return np.column_stack(z)


def read(p):
    with fits.open(p, memmap=False) as h:
        mode = (
            "cut"
            if p.name.startswith("cut")
            else ("spoc" if p.name.startswith("tess") else p.name.split("_")[-1][:3])
        )
        tess = mode in ["cut", "spoc"]
        if mode != "cut":
            assert h[0].header["TICID" if tess else "KEPLERID"] == (
                158626833 if tess else 9146018
            )
        group = (
            int(p.stem[3:])
            if mode == "cut"
            else h[0].header["SECTOR" if tess else "QUARTER"]
        )
        d = h[1].data
        time = d["TIME"].astype(float) + (2167 if tess else 0)
        # FFI stamps have some timestamps recorded in single precision.
        step = np.nanmedian(np.diff(time))
        u = (d["QUALITY" if tess else "SAP_QUALITY"] == 0) & np.isfinite(time)
        r = dict(
            file=p.name,
            mode=mode,
            group=group,
            total=len(time),
            step_min=step * 1440,
            q_zero=u.sum(),
            status="used",
            n=0,
        )
        if mode == "cut":
            u &= np.isfinite(d["FLUX"]).all((1, 2))
            val = ffi(h, r, time[u], u, step)
            if val is None:
                return r, None
        else:
            val = np.column_stack([d["PDCSAP_FLUX"], d["SAP_FLUX"]]).astype(float)
            u &= np.isfinite(val).all(1)
            val = val[u]
            r["flux_e_s"] = np.median(val[:, 1])
            val = (val / np.median(val, axis=0) - 1) * 1e6
        t = time[u]
        assert np.all(np.diff(t) > 0)
        # Veto extreme outliers on a 6h running median. Keep a record of the resulting counts.
        window = max(11, int(0.125 / step) * 2 + 1)
        res = val[:, 0] - median_filter(val[:, 0], window, mode="nearest")
        ok = np.abs(res) < max(7 * mad(res), 1800)
        if mode == "cut":
            ok &= np.abs(val[:, 0]) < 0.25e6
        y, a = val[ok].T
        t = t[ok]
        scatter = deltas(y)
        r.update(
            n=len(t),
            first=t[0],
            last=t[-1],
            sigma_diff=scatter,
            alt_sigma_diff=deltas(a),
        )
        return r, pd.DataFrame(
            dict(
                file=p.name,
                mode=mode,
                group=group,
                t=t,
                y=y,
                a=a,
                step=step,
                sigma=scatter,
            )
        )


def pack():
    warnings.filterwarnings("ignore", module="astropy.wcs")
    ledger = []
    sets = []
    for pattern in ["*_llc.fits", "*_slc.fits", "tess*fits", "cut*fits"]:
        for path in sorted(C.glob(pattern)):
            r, v = read(path)
            ledger.append(r)
            if v is not None:
                sets.append(v)
    d = pd.concat(sets, ignore_index=True).sort_values(["t", "mode"])
    ledger = pd.DataFrame(ledger)
    ledger.to_csv(D / "exposures.csv", index=False, float_format="%.12g")
    print(ledger.groupby("mode")[["total", "q_zero", "n"]].sum())
    d.to_pickle(C / "photometry.pkl")


if __name__ == "__main__":
    pack()
