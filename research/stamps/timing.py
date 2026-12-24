"""IRIS cross-checks and time-variable eclipse profiles in the NGC 6791 field."""

from literature import *
from scipy.signal import find_peaks
from scipy.ndimage import median_filter
from scipy.stats import pearsonr


def load(k):
    h = fits.getdata(root / f"iris{k}.fits")
    t = h["TIME"].astype(float)
    y = h["CORRECTED_FLUX"].astype(float)
    j = h["CADENCE"].astype(int)
    good = np.isfinite(t + y)
    t, y, j = t[good], y[good], j[good]
    # Broad IRIS residuals are already normalized. Remove only extreme excursions and per-gap offsets.
    y -= np.median(y)
    for i in np.split(np.arange(len(j)), np.where(np.diff(j) > 40)[0] + 1):
        y[i] -= np.median(y[i])
    bound = max(15 * np.median(abs(y)), 1.25 * np.percentile(abs(y), 99.8))
    return t, y.clip(-bound, bound), j


def spectrum(t, y, j):
    n = next_fast_len(3 * (j[-1] - j[0] + 1))
    z = np.zeros(j[-1] - j[0] + 1)
    z[j - j.min()] = y
    f = np.fft.rfftfreq(n, (t[-1] - t[0]) / (j[-1] - j[0]))
    a = abs(rfft(z, n=n)) * (2 / len(t))
    peaks, _ = find_peaks(a, distance=9)
    peaks = peaks[f[peaks] > 0.03]
    u = peaks[np.argsort(-a[peaks])[:5]]
    return np.column_stack((f[u], a[u]))


def harm(t, y, p):
    # Global and 36-day simultaneous sine fits. Separate symmetric and antisymmetric changes.
    fund = 1 / p
    m = min(10, int(23.9 / fund))
    phase = (t % p) / p

    def design(ph):
        arg = np.outer(ph, np.arange(1, m + 1)) * 2 * np.pi
        return np.column_stack([np.ones(len(ph)), np.cos(arg), np.sin(arg)])

    H = design(phase)
    c = np.linalg.lstsq(H, y, rcond=None)[0]
    grid = np.arange(1500) / 1500
    A = design(grid)
    ref = A @ c
    center = grid[ref.argmin()]
    half = (grid - center + 0.25) % 1 < 0.50
    derivative = -np.gradient(ref, 1 / 1500) / (p * 86400)

    def shift(f, mask):
        opt = np.linalg.lstsq(
            np.column_stack([np.ones(mask.sum()), ref[mask], derivative[mask]]),
            f[mask],
            rcond=None,
        )[0]
        return opt[1], opt[2] / opt[1] if opt[1] > 0.15 else np.nan

    rows = []
    for i in range(41):
        ok = (t >= 131 + 36 * i) & (t < 167 + 36 * i)
        if ok.sum() < 510:
            continue
        mat = H[ok]
        xi = np.linalg.lstsq(mat, y[ok], rcond=None)[0]
        ph = A @ xi
        d, b = shift(ph, half)
        r, a = shift(ph, ~half)
        rows.append([np.median(t[ok]), ok.sum(), d, r, b, a])
    R = pd.DataFrame(
        rows, columns=["time", "n", "scale_p", "scale_s", "primary", "secondary"]
    ).dropna()
    for k in ["primary", "secondary"]:
        R[k] -= np.polyval(np.polyfit(R.time, R[k], 1), R.time)
    R["common"] = (R.primary + R.secondary) / 2
    R["differential"] = (R.primary - R.secondary) / 2
    return R


def run():
    A = paper()
    rows = []
    timings = []
    for k in pd.read_csv("iris_receipts.csv").query("n>0").kic:
        p = A[A.kic == str(k)].iloc[0]
        t, y, j = load(k)
        freq = spectrum(t, y, j)
        row = {
            "kic": k,
            "table": p["table"],
            "period": p.period,
            "n": len(t),
            "tmin": min(t),
            "tmax": max(t),
        }
        for i, (f, a) in enumerate(freq):
            row.update({f"f{i + 1}": f, f"a{i + 1}": a})
        if p["table"] in (1, 5) and p.period < 2:
            R = harm(t, y, p.period)
            R.insert(0, "kic", k)
            timings.append(R)
            row.update(
                chunks=len(R),
                rho=R.primary.corr(R.secondary),
                common_sd=R.common.std(),
                diff_sd=R.differential.std(),
            )
            print(
                k,
                np.round(
                    [p.period, *freq[0], row["rho"], row["common_sd"], row["diff_sd"]],
                    6,
                ),
                flush=True,
            )
        rows.append(row)
    pd.DataFrame(rows).to_csv("iris_spectra.csv", index=False, float_format="%.9g")
    pd.concat(timings).to_csv("clocks.csv", index=False, float_format="%.6f")


if __name__ == "__main__":
    run()
