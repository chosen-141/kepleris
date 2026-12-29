"""Finite circular source on a spherical star, with explicit limb crossing.
This tests one geometrical interpretation. A passband brightness temperature is conditional.
"""

from pathlib import Path
import sys
import hashlib
import numpy as np
import pandas as pd
from scipy.optimize import least_squares, brentq
from columns import P, R, Q, A

nodes = {n: np.polynomial.legendre.leggauss(n) for n in [16, 64]}


def project(mu, r, u, n=16):
    # Integrate over a cap of angular radius r. d+e*cos(phi) = ray cosine.
    # The illuminated and observer-facing azimuth range runs from -h to h.
    x, w = nodes[n]
    wc = 0.5 * (1 - np.cos(r))
    cos_theta = 1 - wc * (1 + x)
    d = mu[:, None] * cos_theta
    e = np.sqrt(np.clip((1 - mu[:, None] ** 2) * (1 - cos_theta**2), 0, 1))
    h = np.arccos(np.clip(-d / np.maximum(e, 1.0e-15), -1, 1))
    s = np.sin(h)
    vis = d * h + e * s
    vis2 = (d * d + 0.5 * e * e) * h + 2 * d * e * s + 0.25 * e * e * np.sin(2 * h)
    return np.maximum(0, 2 * wc / np.pi * (((1 - u) * vis + u * vis2) @ w))


def contrast_law(cache):
    p = cache / "tess.txt"
    archive = pd.read_csv(R.parent / "energy" / "calibrations.csv").set_index("file")
    assert (
        hashlib.sha256(p.read_bytes()).hexdigest() == archive.loc["tess.txt", "sha256"]
    )
    wave, r = np.loadtxt(p, delimiter=",", skiprows=7, unpack=True)

    def signal(T):
        return np.trapezoid(r / wave**4 / np.expm1(14387768.77 / (wave * T)), wave)

    star = signal(A.Teff)
    return lambda T: signal(T) / star - 1


def solve(t, y, s, flash, law, T, inc, free_u, omit=-1):
    contrast = law(T)
    i = np.deg2rad(inc)

    def geometry(t, b, shift):
        lat = np.arctan(b * np.tan(i))
        return np.cos(lat) * np.sin(i) * np.cos(
            2 * np.pi * (t - 148 - shift) / P
        ) + np.sin(lat) * np.cos(i)

    def model(z, t, n=16):
        base, slope, shift, b, r, f, t1, t2 = z[:8]
        limb = z[8] if free_u else 0
        mu = geometry(t, b, shift)
        v = project(mu, r, limb, n)
        decay = (1 - f) * np.exp(-(t - 148) / t1) + f * np.exp(-(t - 148) / t2)
        return base + slope * (t - 500) / 500 + contrast * v * decay

    r = np.arcsin(np.sqrt(2.4 / contrast))
    init = [-0.05, 0, 23, 1 if free_u else 0.74, r, 0.19, 110, 450, 0.5]
    lo = [-0.20, -0.1, -75, -0.5, 0.002, 0, 20, 250, 0]
    hi = [0.20, 0.1, 75, 1.6, 0.8, 1, 250, 3000, 1]
    valid = np.floor((t - 15) / 60) != omit

    def loss(z):
        return ((model(z, t) - y) / s)[valid]

    k = 9 if free_u else 8
    fit = least_squares(
        loss, init[:k], bounds=(lo[:k], hi[:k]), x_scale="jac", max_nfev=500
    )
    assert fit.success
    base, slope, shift, b, r, f, t1, t2 = fit.x[:8]
    u = fit.x[8] if free_u else 0
    rms = np.sqrt(np.mean(fit.fun**2))
    err = np.max(abs(model(fit.x, t, n=64) - model(fit.x, t)))
    # At the flash, ask what radiance would be needed in this identical cap.
    mu = geometry(np.array([0.0]), b, shift)
    q = project(mu, r, u, n=64)[0]
    q0 = project(mu, r, 0.0, n=64)[0]
    required = flash / q if q > 1.0e-13 else np.inf
    T_required = (
        brentq(lambda x: law(x) - required, A.Teff, 1.0e7)
        if required < law(1.0e7)
        else np.inf
    )
    tgrid = np.arange(10.0, 1120.0, 0.1)
    signal = model(fit.x, tgrid) - base - slope * (tgrid - 500) / 500
    delays = []
    for j in range(3):
        phase = tgrid - 148 - j * P
        g = abs(phase) < 145
        delays.append(phase[g][np.argmax(signal[g])])
    pre = model(fit.x, np.array([0.0]), n=64)[0] - base + slope
    j = np.rint((t - 148) / P).astype(int)
    x = t - 148 - j * P
    v = model(fit.x, t, n=64)
    xcorr = []
    for k2 in [1, 2]:
        code = (j == k2) & (abs(x) <= 125)
        shifts = [
            np.corrcoef(np.interp(x[code] - l, x[j == 0], v[j == 0]), v[code])[0, 1]
            for l in range(-50, 51)
        ]
        xcorr.append(np.argmax(shifts) - 50)
    if pre < 1.0e-10:
        pre = 0.0
    return [
        omit,
        T,
        inc,
        u,
        rms,
        base,
        slope,
        shift,
        b,
        np.rad2deg(np.arctan(b * np.tan(i))),
        np.rad2deg(r),
        0.5 * (1 - np.cos(r)),
        f,
        t1,
        t2,
        mu[0],
        q,
        q0,
        pre,
        flash,
        flash / pre if pre > 0 else np.inf,
        T_required,
        *delays,
        delays[1] - delays[0],
        delays[2] - delays[0],
        *xcorr,
        err,
    ]


def run(cache):
    law = contrast_law(cache)
    data = pd.read_csv(R / "fits.csv")
    h = (
        pd.read_csv(Q / "crests.csv")
        .query('cadence_s==20 and reduction=="pdc" and stage=="first"')
        .set_index("baseline")
        .height
    )
    # Express local peak excess in units of sector median.
    flash = (1 + h.sector) * h.local / (1 + h.local)
    rows = []
    for T in [6000, 9000, 12000, 15000]:
        for i in [15, 45, 75] if T == 9000 else [45]:
            for limb in [True, False]:
                v = solve(
                    data["min"].values,
                    data.y.values,
                    np.array([2, 0.2, 0.06])[data.cycle.values],
                    flash,
                    law,
                    T,
                    i,
                    limb,
                )
                rows.append(v)
    for b in range(18):
        rows.append(
            solve(
                data["min"].values,
                data.y.values,
                np.array([2, 0.2, 0.06])[data.cycle.values],
                flash,
                law,
                9000,
                45,
                True,
                b,
            )
        )
    G = pd.DataFrame(
        rows,
        columns="omit T_ref inc u rms base slope shift b lat radius star_fraction slow_fraction tau1 tau2 flash_mu flash_projection unweighted_projection flash_pred flash_obs factor T_required peak_A peak_B peak_C shift_B shift_C xcorr_B xcorr_C integration_error".split(),
    )
    G.to_csv(R / "caps.csv", index=False, float_format="%.10g")
    print(
        G[
            [
                "T_ref",
                "inc",
                "u",
                "rms",
                "lat",
                "radius",
                "tau1",
                "tau2",
                "flash_mu",
                "flash_pred",
                "factor",
                "T_required",
                "shift_B",
                "shift_C",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
