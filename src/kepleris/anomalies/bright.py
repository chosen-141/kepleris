"""Offline tests of recurring positive excursions in four preselected Kepler apertures."""
from __future__ import annotations

import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.optimize import least_squares, minimize_scalar
from scipy.signal import find_peaks

from .catalog_light import product, strength

TARGETS = {5545866: 11, 5395645: 11, 5567130: 11, 9848000: 12}


def read(cache, k, q):
    path = cache / Path(product(k, q)).name
    with fits.open(path, memmap=False) as hdus:
        header = hdus[0].header
        if header["KEPLERID"] != k or header["QUARTER"] != q:
            raise ValueError("Unexpected observation")
        table = hdus[1].data
        fields = ["TIME", "PDCSAP_FLUX", "SAP_FLUX", "SAP_BKG", "MOM_CENTR1", "MOM_CENTR2"]
        data = np.array([table[col] for col in fields], float)
        good = (table["SAP_QUALITY"] == 0) & np.isfinite(data[:3]).all(axis=0)
        return data[:, good], header["CHANNEL"], hdus[1].header["CROWDSAP"]


def residual(t, y):
    x = t - np.mean(t)
    return y - np.polyval(np.polyfit(x, y, 1), x)


def basis(t, freq):
    angle = np.outer(t, 2*np.pi*np.asarray(freq))
    return np.column_stack((np.ones(len(t)), np.cos(angle), np.sin(angle)))


def best(t, y):
    periodogram = LombScargle(t, y)
    freq, power = periodogram.autopower(minimum_frequency=.15, maximum_frequency=3,
                                         samples_per_peak=10, method="fast")
    seed = freq[np.argmax(power)]
    tol = .15 / np.ptp(t)
    return minimize_scalar(lambda f: -periodogram.power(f, method="cython"),
                           bounds=(seed-tol, seed+tol), method="bounded").x


def fit(t, y, harmonic=False):
    """Fit three sine/cosine pairs and a constant to one window."""
    def solve(freq):
        design = basis(t, freq)
        coeff = np.linalg.lstsq(design, y, rcond=None)[0]
        return coeff, y - design @ coeff

    def expand(trial):
        return np.arange(1, 4)*trial[0] if harmonic else trial

    initial, remaining = [], y
    for _ in range(1 if harmonic else 3):
        initial.append(best(t, remaining))
        _, remaining = solve(initial)
    start = np.asarray(initial)
    tol = .4 / np.ptp(t)
    result = least_squares(lambda f: solve(expand(f))[1], start, bounds=(start-tol, start+tol))
    freq = expand(result.x)
    return freq, solve(freq)[0]


def holdout(t, p):
    train = t < t.min() + np.ptp(t)*2/3
    tr, te = t[train], t[~train]
    y = residual(tr, p[train])
    test = residual(te, p[~train])
    scores = {}
    for name, harmonic in [("harm", True), ("multi", False)]:
        freq, coeff = fit(tr, y, harmonic)
        prediction = basis(te, freq) @ coeff
        diff = test - residual(te, prediction)
        scores[name + "_skill"] = 1 - np.sum(diff**2) / np.sum(test**2)
    return scores


def excursions(t, p, sap, bkg, c1, c2, f):
    """Identify peaks without a fold, retaining only peaks with measured shoulders."""
    amp = np.percentile(p, 99.5) - np.percentile(p, .5)
    candidates, _ = find_peaks(p, prominence=.30*amp, distance=24)
    accepted = []
    widths = []
    for i in candidates:
        dt = t - t[i]
        peak = np.abs(dt) <= .035
        left = (dt >= -.55) & (dt <= -.35)
        right = (dt >= .35) & (dt <= .55)
        if peak.sum() < 3 or min(left.sum(), right.sum()) < 6:
            continue
        def excess(y):
            return np.median(y[peak]) - (np.median(y[left]) + np.median(y[right]))/2
        dp = excess(p)
        if dp > 0 and p[i] > 0:
            threshold = np.median(p[peak]) - dp/2
            lo = hi = i
            while lo > 0 and p[lo] > threshold and t[lo]-t[lo-1] < .035:
                lo -= 1
            while hi+1 < len(t) and p[hi] > threshold and t[hi+1]-t[hi] < .035:
                hi += 1
            if p[lo] <= threshold and p[hi] <= threshold:
                widths.append((t[hi] - t[lo])*24.)
            accepted.append([t[i], dp, excess(sap), excess(bkg),
                             np.hypot(excess(c1), excess(c2))])
    if len(accepted) < 3:
        raise ValueError("Insufficient peaks")
    times, height, raw, bg, move = np.asarray(accepted).T
    phase = times*f
    concentration = abs(np.mean(np.exp(2j*np.pi*phase)))
    i = np.argmax(height)
    p10, median, p90 = np.percentile(height, [10, 50, 90])
    return dict(n_peak=len(times), n_width=len(widths), median_width_h=np.median(widths), p10_pct=p10, median_pct=median, p90_pct=p90,
                peak_bkjd=times[i], peak_pct=height[i], sap_peak_pct=raw[i],
                sap_positive=int((raw > 0).sum()), median_spacing_d=np.median(np.diff(times)),
                phase_R=concentration, median_shift_mpix=np.nanmedian(move)*1000,
                bkg_at_peak=bg[i], shift_at_peak_mpix=move[i]*1000)


def components(t, y, freq):
    """Avoid reporting a separate sum component if f2 overlaps 2 f1."""
    f1, f2, f3 = freq
    collision = abs(f2-2*f1) < 1/np.ptp(t)
    modes = [f1, f2, f3] if collision else [f1, f2, f3, 2*f1, f1+f2]
    X = basis(t, modes)
    coeff = np.linalg.lstsq(X, y, rcond=None)[0]
    count = len(modes)
    z = coeff[1:count+1] - 1j*coeff[count+1:]
    out = dict(amp_f1_pct=abs(z[0]), amp_f2_pct=abs(z[1]), amp_f3_pct=abs(z[2]),
               freq_resolution=1/np.ptp(t))
    if not collision:
        # Conditional uncertainty with fitted frequencies held fixed. Use a
        # four-day block wild bootstrap on residuals to preserve time sampling.
        residuals = y - X @ coeff
        block = np.floor((t-t.min())/4).astype(int)
        signs = np.random.default_rng(9182).choice([-1,1], size=(block.max()+1,199))
        delta = np.linalg.pinv(X) @ (residuals[:, None] * signs[block])
        bootstrap = abs(z[-1] + delta[count] - 1j*delta[-1])
        low, high = np.percentile(bootstrap, [5,95])
        out.update(amp_2f1_pct=abs(z[3]), amp_sum_pct=abs(z[4]),
                   sum_p05=low, sum_p95=high,
                   closure_rad=np.angle(z[4]/(z[0]*z[1])))
    return out


@lru_cache(maxsize=1)
def cached_observations(cache):
    ranked = pd.read_csv(cache / "ranked.csv", usecols=["kepid", "ra", "dec"])
    return ranked, pd.read_csv(cache / "details.csv")


def aligned(cache, k, other, q):
    """Compare zero-lag correlation with all circular shifts, preserving cadence masks."""
    series = []
    for star in (k, other):
        with fits.open(cache / Path(product(star, q)).name, memmap=False) as hdus:
            d = hdus[1].data
            valid = (d["SAP_QUALITY"] == 0) & np.isfinite(d["PDCSAP_FLUX"])
            t = d["CADENCENO"][valid].astype(int)
            data = residual(t, d["PDCSAP_FLUX"][valid].astype(float))
            series.append((t, data))
    start = min(t[0] for t, _ in series)
    end = max(t[-1] for t, _ in series)
    fields = []
    for t, data in series:
        x = np.zeros(end-start+1)
        x[t-start] = data
        fields.append(np.fft.fft([x, x*x, (x != 0).astype(float)]))
    left, right = fields
    def product_sum(i,j):
        return np.fft.ifft(left[i]*right[j].conj()).real
    n = product_sum(2,2)
    a, b = product_sum(0,2), product_sum(2,0)
    r = (product_sum(0,0)-a*b/n)/np.sqrt((product_sum(1,2)-a*a/n)*(product_sum(2,1)-b*b/n))
    return r[0], np.mean(abs(r) >= abs(r[0]))


def controls(cache, k, q, channel, f, peak):
    """Use the four nearest other archived targets within 1.5 degrees on this channel."""
    ranked, available = cached_observations(cache)
    pool = available[(available.q == q) & (available.status == "ok")].kepid
    target = ranked[ranked.kepid == k].iloc[0]
    subset = ranked[ranked.kepid.isin(pool) & ranked.kepid.ne(k)].copy()
    subset["distance"] = np.hypot((subset.ra-target.ra)*np.cos(np.deg2rad(target.dec)),
                                  subset.dec-target.dec)
    records = []
    for row in subset[subset.distance < 1.5].sort_values("distance").itertuples():
        file = cache / Path(product(row.kepid, q)).name
        if fits.getheader(file)["CHANNEL"] != channel:
            continue
        (t,p,*_), _, _ = read(cache, row.kepid, q)
        p = 100*(p/np.median(p)-1)
        dt = t - peak
        masks = [abs(dt) < .035, (dt >= -.55)&(dt <= -.35), (dt >= .35)&(dt <= .55)]
        delta = np.nan
        if all(m.sum() >= minimum for m, minimum in zip(masks, [2,5,5])):
            top, left, right = [np.median(p[m]) for m in masks]
            delta = top - (left + right)/2
        records.append((row.kepid, strength(t, p, f), delta))
        if len(records) == 4:
            break
    measured = [row[2] for row in records if np.isfinite(row[2])]
    extra = {}
    if measured:
        neighbor = max((r for r in records if np.isfinite(r[2])), key=lambda r: r[2])[0]
        corr, tail = aligned(cache,k,neighbor,q)
        extra = dict(control_max_id=neighbor, sync_r=corr, shift_fraction=tail)
    return dict(**extra, control_ids="|".join(str(row[0]) for row in records),
                control_max_power=max((r[1] for r in records), default=np.nan),
                control_n_event=len(measured), control_max_pct=max(measured,default=np.nan))


def inspect(cache, k, q):
    (time, p, s, b, c1, c2), channel, crowd = read(cache, k, q)
    p = 100 * (p / np.median(p) - 1)
    s = 100 * (s / np.median(s) - 1)
    t = time - time.mean()
    y = residual(t, p)
    freq, _ = fit(t, y)
    f1, f2, f3 = freq
    events = excursions(time, p, s, b, c1, c2, f1)
    comparison = controls(cache, k, q, channel, f1, events["peak_bkjd"])
    return dict(kepid=k, quarter=q, channel=channel, n=len(t), start=time[0], end=time[-1],
                crowdsap=crowd, f1=f1, f2=f2, f3=f3, period_d=1/f1,
                pdc_power=strength(t,p,f1), sap_power=strength(t,s,f1),
                bkg_power=strength(t,b,f1), c1_power=strength(t,c1,f1), c2_power=strength(t,c2,f1),
                f2_sap_power=strength(t,s,f2), f2_bkg_power=strength(t,b,f2),
                f2_centroid_max=max(strength(t,c1,f2),strength(t,c2,f2)),
                **components(t, y, freq), **events, **holdout(t,p), **comparison)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("research/bright.csv"))
    args = parser.parse_args()
    results = pd.DataFrame([inspect(args.cache,k,q) for k,late in TARGETS.items() for q in (2,late)])
    results.round(7).to_csv(args.output,index=False)
    print(results.round(5).T.to_string())
