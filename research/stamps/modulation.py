"""Does the slower, non-eclipsing variation come from the same position as V31?"""

import numpy as np, pandas as pd
from transit_pixel.locate import cut, project, neighbors, QUARTERS
from astropy.timeseries import LombScargle
from dipfit import raw
from scipy.signal import find_peaks


def remove(t, v):
    # Project off a separate linear baseline per 9-day interval.
    out = v.copy()
    for j in np.unique(np.floor(t / 9)):
        m = np.floor(t / 9) == j
        H = np.stack([np.ones(m.sum()), t[m] - 9 * j], axis=1)
        out[m] -= H @ np.linalg.lstsq(H, v[m], rcond=None)[0]
    return out


def main():
    T, P = pd.read_csv("transit_fit.csv").value[:2]

    def use(t):
        return abs((t - T + P / 4) % (P / 2) - P / 4) > 0.095

    t, y = raw()
    m = use(t)
    t, y = t[m], y[m]
    y = remove(t, y)
    ff = np.linspace(0.24, 0.39, 7501)
    records = []
    for k in [-1, *range(16)]:
        m = np.ones(len(t), bool) if k < 0 else np.floor((t - 131.5) / 94) == k
        if m.sum() < 500:
            continue
        gg = LombScargle(t[m], y[m]).power(ff, method="fast")
        a = gg.argmax()
        records.append(
            [k, t[m].mean(), m.sum(), 1 / ff[a], gg[a], gg[np.argmin(abs(ff - 1 / P))]]
        )
    df = pd.DataFrame(
        records, columns=["block", "bkjd", "n", "best_period", "power", "orbital_power"]
    )
    df.to_csv("modulation.csv", index=False, float_format="%.8g")
    print(df.round(4))
    # Use IRIS as a matched template to test for localization, allowing arbitrary phase changes.
    target, z, g = neighbors()
    u, v = np.meshgrid(np.arange(-7, 7.01, 0.125), np.arange(-7, 7.01, 0.125))
    offsets = np.column_stack([u.ravel(), v.ravel()])
    rows = []
    for q in QUARTERS:
        d = cut(q, "raw", target)
        ts = d["t"]
        mask = use(ts)
        w = ts[mask]
        A = d["A"][mask].reshape(len(w), -1).astype(float)
        valid = np.isfinite(A).all(axis=1)
        w, A = w[valid], A[valid]
        A = remove(w, A)
        # Match a smooth 3.23-day wave learned in IRIS in separate 24-day intervals.
        f = 1 / df.best_period.iloc[0]
        H = np.stack([np.cos(2 * np.pi * f * w), np.sin(2 * np.pi * f * w)], axis=1)
        x = np.zeros(len(w))
        for j in np.unique(np.floor(w / 24)):
            m = np.floor(w / 24) == j
            m0 = np.floor(t / 24) == j
            if m0.sum() < 120:
                continue
            I = np.stack(
                [np.cos(2 * np.pi * f * t[m0]), np.sin(2 * np.pi * f * t[m0])], axis=1
            )
            x[m] = H[m] @ np.linalg.lstsq(I, y[m0], rcond=None)[0]
        x = remove(w, x)
        K = project(d, offsets, z)
        r = x @ A / (x @ x) @ K.T
        a = r.argmax()
        rows.append([q, len(w), np.std(x), *offsets[a], r[a], r[len(r) // 2]])
    R = pd.DataFrame(
        rows, columns=["quarter", "n", "rms_model", "east", "north", "peak", "at_gaia"]
    )
    print(R)
    R.to_csv("modulation_position.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    main()
