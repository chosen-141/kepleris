"""Difference first moments in the crowded TIC 206556679 aperture."""

from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.signal import find_peaks
from astropy.io import fits
from astropy.timeseries import LombScargle
from astropy.wcs import WCS
from series import ROOT, flags, mad, read
from short import windows

TIC = 206556679


def coordinates(fn):
    with fits.open(fn) as h:
        d = h[2].header
        W = WCS(d)
        origin = np.array([d["CRVAL1P"], d["CRVAL2P"]])
        mask = (h[2].data & 2) > 0
        cells = np.column_stack(np.where(mask))[:, ::-1] + origin
        date = 2014.95 + float(h[1].header["TSTART"]) / 365.25
    g = pd.read_csv(ROOT / "field.csv", dtype={"Source": str})
    g = g[g.Source.isin(["4910314961376339584", "4910314995736077056"])]
    ra = g.RA_ICRS + g.pmRA * (date - 2016) / (3600000 * np.cos(np.radians(g.DE_ICRS)))
    dec = g.DE_ICRS + g.pmDE * (date - 2016) / 3600000
    sources = W.all_world2pix(np.column_stack([ra, dec]), 0) + origin
    return cells, sources, origin, W


def prediction(cells, xy, width):
    d = xy[:, None, :] - cells[None, :, :]
    kernel = (ndtr((d + 0.5) / width) - ndtr((d - 0.5) / width)).prod(axis=-1)
    return kernel @ cells / kernel.sum(axis=1, keepdims=True)


def project(U, Z):
    return Z - U @ np.linalg.lstsq(U, Z, rcond=None)[0]


def norm(x):
    return (x - x.mean()) / np.std(x)


def group(H, version):
    t, f = H[:, 0], H[:, 2]
    m = np.median(H[:, 4:6], axis=0)
    r = f / np.median(f)
    Y = np.column_stack([r - 1, (H[:, 4:6] - m) * r[:, None]])
    x, y = map(norm, H[:, 6:8].T)
    D = np.column_stack([x, y, x * x, x * y, y * y, norm(H[:, 3])])
    if version == 1:
        D = D[:, :2]
    if version == 2:
        D = np.ones((len(t), 1))
    # Remove piecewise constants and slopes from all regression columns identically.
    blocks = ((t - t.min()) // (3 if version != 1 else 5)).astype(int)
    A = np.column_stack([Y, D])
    for z in np.unique(blocks):
        k = blocks == z
        A[k] = project(np.column_stack([k[k] * 1.0, t[k] - t[k].mean()]), A[k])
    step = 0.00695
    ids = ((t - t[0]) / step).astype(int)
    avg = np.column_stack(
        [np.bincount(ids, weights=x) for x in np.column_stack([t, A]).T]
    )
    n = np.bincount(ids)
    keep = n >= 4
    out = avg[keep] / n[keep, None]
    # Position regression after binning. Constant-only variant for sensitivity.
    Z = project(out[:, 4:], out[:, 1:4]) if version != 2 else out[:, 1:4]
    return out[:, 0], Z, m


def peaks(t, y):
    ls = LombScargle(t, y)
    x, z = ls.autopower(
        minimum_frequency=0.4, maximum_frequency=12.0, samples_per_peak=12
    )
    ids = find_peaks(z, distance=15)[0]
    return x, z, ids[z[ids].argsort()[::-1]][:12]


def harmonic(t, Y, m, f):
    X = np.column_stack(
        [np.ones(len(t)), np.cos(2 * np.pi * f * t), np.sin(2 * np.pi * f * t)]
    )
    fit = np.linalg.lstsq(X, Y, rcond=None)[0][1:]
    vec = fit[:, 0]
    return np.r_[
        np.linalg.norm(vec),
        m + vec @ fit[:, 1:] / (vec @ vec),
        np.linalg.norm(np.array([vec[1], -vec[0]]) @ fit[:, 1:]) / (vec @ vec),
    ]


def flare(H, epoch, half, pre):
    t = (H[:, 0] - epoch) * 1440
    use = (t > -pre) & (t < -5)
    good = (t >= -0.5) & (t < half)
    m = np.median(H[use, 4:6], axis=0)
    r = H[:, 2] / np.median(H[use, 2])
    Y = np.column_stack([r - 1, (H[:, 4:6] - m) * r[:, None]])
    x, y = H[:, 6:8].T
    D = np.column_stack([np.ones(len(t)), x, y, t / 60])
    Y -= D @ np.linalg.lstsq(D[use], Y[use], rcond=None)[0]
    z = Y[good].sum(axis=0)
    return np.r_[z[0], m + z[1:] / z[0], good.sum()]


def run(cache):
    cands = flags()
    g = cands[cands.tic == TIC]
    rows = []
    waves = []
    loc = []
    kernel = []
    for fn, subset in g.groupby("filename"):
        s = subset.sector.iloc[0]
        path = cache / fn.replace("s_lc.fits", "a_fast-lc.fits")
        cells, xy, origin, W = coordinates(path)
        print(s, "xy", xy)
        for width in [0.5, 0.65, 0.8, 0.95, 1.1]:
            q = prediction(cells, xy, width)
            print("psf", width, q.flatten())
            kernel.append([s, width, *xy.flatten(), *q.flatten()])
        H = read(path)
        H = H[(H[:, 9] == 0) & np.isfinite(H[:, :8]).all(1)]
        for row in subset.itertuples():
            t = H[:, 0]
            core = np.flatnonzero(abs(t - row.btjd) * 1440 < 3.95)
            if not len(core):
                continue
            j = core[H[core, 1].argmax()]
            for half in [0.16, 2.0, 6.0]:
                for pre in [30, 60, 90]:
                    r = flare(H, t[j], half, pre)
                    if half == 2 and pre == 60:
                        print("flare", row.Index, t[j], r)
                    loc.append([s, row.Index, t[j], half, pre, *r])
        # Excise flagged episodes and high-pass outliers before fitting periodic modulation.
        k = np.ones(len(H), bool)
        for b in subset.btjd:
            k &= ((H[:, 0] - b) * 1440 < -10) | ((H[:, 0] - b) * 1440 > 60)
        k &= np.abs(H[:, 0] - 4184.5) > 1.0
        hf = H[:, 2] - windows(H[:, 2], 181)
        k &= abs(H[:, 2] / np.median(H[:, 2]) - 1) < 0.065
        k &= abs(hf) < 5 * mad(hf)
        for variant in range(3):
            t, Y, m = group(H[k], variant)
            x, z, ids = peaks(t, Y[:, 0])
            if variant == 0:
                print("peaks", np.c_[x[ids], 1 / x[ids], z[ids]].round(5))
                for j in ids:
                    waves.append([s, x[j], 1 / x[j], z[j]])
                ff = np.r_[1 / 0.258947214, 1 / 1.0006, x[ids[:5]]]
            for f in ff:
                a = harmonic(t, Y, m, f)
                block = ((t - t.min()) // 3).astype(int)
                b = np.array(
                    [
                        harmonic(t[block != k], Y[block != k], m, f)
                        for k in np.unique(block)
                    ]
                )
                err = b.std(0) * np.sqrt(len(b) - 1)
                if variant == 0:
                    print("fit", f, a.round(5), err.round(5))
                rows.append([s, variant, f, *a, *err])
    for values, cols, file in [
        (
            rows,
            "sector variant frequency amplitude x y cross amp_err x_err y_err cross_err",
            "moments",
        ),
        (waves, "sector frequency period power", "waves"),
        (loc, "sector event btjd after pre excess x y n", "flare_moments"),
        (
            kernel,
            "sector width target_x target_y nearby_x nearby_y modeled_target_x modeled_target_y modeled_nearby_x modeled_nearby_y",
            "aperture",
        ),
    ]:
        pd.DataFrame(values, columns=cols.split()).to_csv(
            ROOT / (file + ".csv"), index=False, float_format="%.12g"
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("cache", type=Path)
    run(p.parse_args().cache)
