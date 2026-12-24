"""Time, pointing and spatially resolved Fourier screening of Kepler superstamps."""

import gzip, io, sys
from astropy.io import fits
from astropy.wcs import WCS
from scipy.fft import rfft, next_fast_len
from scipy.ndimage import gaussian_filter, maximum_filter
import numpy as np
import pandas as pd
from download import root, stamp


def prep(file):
    with fits.open(io.BytesIO(gzip.decompress(file.read_bytes()))) as h:
        hd = h[2].header
        info = [h[0].header[k] for k in ["KEPLERID", "QUARTER", "CHANNEL"]]
        w = WCS(hd)
        d = h[1].data
        pos = np.column_stack([d["TIME"], d["POS_CORR1"], d["POS_CORR2"]]).astype(float)
        # Corrected cosmic rays (target and background) are effectively ubiquitous in 2000-pixel fields.
        valid = (d["QUALITY"] & ~(128 | 8192) == 0) & np.isfinite(pos).all(1)
        t, a, b = pos[valid].T
        j = d["CADENCENO"][valid].astype(int)
        flux = d["FLUX"][valid].astype("f4")
        n, ny, nx = flux.shape
        X = flux.reshape(n, -1)
        med = np.nanmedian(X, axis=0)
        X = np.nan_to_num(X - med)
        # Independent baseline on either side of each long gap.
        z = (t - t.mean()) / np.ptp(t)
        a -= a.mean()
        b -= b.mean()
        design = np.array([z**2, z**3, a, b, a * a, b * b, a * b, z * a, z * b])
        seg = np.cumsum(np.diff(t, prepend=t[0]) > 0.45)
        design = np.vstack(
            [design] + [c for k in np.unique(seg) for c in [seg == k, z * (seg == k)]]
        ).T
        for iteration in range(2):
            trend = (
                design
                @ np.linalg.lstsq(
                    design, X if iteration == 0 else trend + res, rcond=1e-9
                )[0]
            )
            res = X - trend
            clip = 15 * np.maximum(1e-4, 1.483 * np.median(abs(res), axis=0))
            res = res.clip(-clip, clip)
        return dict(
            t=t,
            j=j,
            res=res.astype("f4").reshape(flux.shape),
            med=med.reshape(ny, nx),
            header=hd.tostring(),
            info=info,
        )


def scan(D):
    t, j, X = D["t"], D["j"], D["res"]
    N, ny, nx = X.shape
    J = j - j.min()
    L = next_fast_len(4 * (J.max() + 1))
    f = np.fft.rfftfreq(L, np.median(np.diff(t) / np.diff(j)))
    # Coherent low-pass spatial filtering keeps the point-source core.
    H = gaussian_filter(X, (0, 0.68, 0.68), mode="constant")
    out = []
    for row in range(0, ny, 2):
        y = H[:, row : row + 2].reshape(N, -1)
        z = np.zeros((y.shape[1], J.max() + 1), dtype="f4")
        z[:, J] = y.T
        amp = np.abs(rfft(z, n=L, axis=1)) * (2 / N)
        # Chunked medians, each >=1 cycle/day wide. Floor from entire upper spectrum.
        base = np.maximum(1e-8, np.median(amp[:, f > 5], axis=1))
        ratio = amp.copy()
        for i in range(0, 24):
            m = (f >= i) & (f < i + 1 + (i == 23))
            scale = np.median(
                amp[:, (f > max(0.15, i - 0.45)) & (f < i + 1.45)], axis=1
            )
            ratio[:, m] /= np.maximum(0.9 * base, scale)[:, None]
        ratio[:, f < 0.40] = 0
        k = ratio.argmax(1)
        idx = np.arange(y.shape[1])
        out.extend(
            np.column_stack(
                [idx % nx, idx // nx + row, f[k], amp[idx, k], ratio[idx, k]]
            )
        )
    out = pd.DataFrame(np.array(out), columns=["x", "y", "f", "amp", "ratio"])
    A = out.ratio.to_numpy().reshape(ny, nx)
    out = out[
        (out.ratio >= 5.8) & (maximum_filter(A, size=5).ravel() == out.ratio)
    ].copy()
    w = WCS(fits.Header.fromstring(str(D["header"])))
    out["ra"], out["dec"] = w.all_pix2world(out.x, out.y, 0)
    return out


def run(file):
    stem = file.name.split("_")[0]
    npz = root / (stem + ".npz")
    csv = root / (stem + ".csv")
    if npz.exists() and csv.exists():
        return
    D = prep(file)
    np.savez(npz, **D)
    out = scan(D)
    out["tile"] = D["info"][0]
    out.to_csv(csv, index=False)
    print(stem, D["info"], D["res"].shape, len(out), flush=True)


if __name__ == "__main__":
    for file in sorted(root.glob("kplr*-" + stamp[int(sys.argv[1])] + "*gz")):
        run(file)
