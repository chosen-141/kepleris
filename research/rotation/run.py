"""Post-selection activity tests for TIC 231090784. Run from the repo root."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.stats import binomtest, spearmanr
from kepleris.validation.focus import MAST, good, pulse_scan, relative

HERE = Path(__file__).resolve().parent
TIC = 231090784
TP = "tess2025258001959-s0097-0000000231090784-0294-s_tp.fits"
DIGEST = "6e0ba20dcc7663504015e9f9eb81f780876331f18f90d043745fc5f9f81854b4"
SEED = 381
DRAWS = 50000


def image_source(cache):
    cache.mkdir(exist_ok=True, parents=True)
    f = cache / 's97.fits'
    if not f.exists():
        r = requests.get(MAST + TP, timeout=120)
        r.raise_for_status()
        if hashlib.sha256(r.content).hexdigest() != DIGEST:
            raise ValueError('Unexpected MAST response')
        f.write_bytes(r.content)
    if hashlib.sha256(f.read_bytes()).hexdigest() != DIGEST:
        raise ValueError('Unexpected S97 image file')
    return f


def pixel_audit(cache, times):
    rng = np.random.default_rng(SEED)
    with fits.open(image_source(cache)) as h:
        assert h[0].header['TICID'] == TIC and h[0].header['SECTOR'] == 97
        d = h[1].data
        t = d['TIME']
        flux = d['FLUX'].astype(float)
        sap = (h[2].data & 2) > 0
        yy, xx = np.indices(sap.shape)
        wcs = WCS(h[2].header)
        # Source and neighbour Gaia DR3 positions, mas/yr at reference epoch 2016.
        sky = np.array([[68.93979620521, -67.11445906764], [68.93421400618, -67.11360671991]])
        pm = np.array([[43.300, 55.648], [-.518, 24.032]]) / 3.6e6
        pm[:, 0] /= np.cos(np.deg2rad(sky[:, 1]))
        pos = wcs.all_world2pix(sky + 9.8*pm, 0)
        radius = np.hypot(xx-pos[0, 0], yy-pos[0, 1])
        out, images = [], []
        for mid in times:
            u = t-mid
            z = np.column_stack([np.ones(len(t)), u, u**2, d['POS_CORR1'], d['POS_CORR2']])
            clean = (d['QUALITY'] == 0) & np.isfinite(z).all(axis=1)
            outside = clean & (abs(u) < .11) & ((u < -.018) | (u > .06))
            on = clean & (abs(u) <= .006)
            x, y = z[outside], flux[outside].reshape(outside.sum(), -1)
            beta = np.linalg.lstsq(x, y, rcond=None)[0]
            # Difference in average pixel flux over the clean 17.28 minute window.
            prediction = z[on].mean(axis=0) @ beta
            diff = flux[on].mean(axis=0) - prediction.reshape(sap.shape)
            images.append(diff)
            def center(img, mask):
                return img[..., mask] @ np.column_stack([xx[mask], yy[mask]]) / img[..., mask].sum(-1, keepdims=True)
            c = center(diff, sap)
            # Resample 3-cadence residual blocks, preserving within-stamp correlations.
            # Fixed design bootstrap, independent of the original peak selection.
            res = (y - x@beta)[:, sap.ravel()]
            def blocks(n):
                cad = d["CADENCENO"][outside]
                valid = np.flatnonzero(cad[2:]-cad[:-2] == 2)
                starts = rng.choice(valid, size=(2000, (n+2)//3))
                return res[(starts[:, :, None]+np.arange(3)).reshape(2000, -1)[:, :n]]
            weights = z[on].mean(axis=0) @ np.linalg.pinv(x)
            err = blocks(on.sum()).mean(1) - np.einsum('j,ijk->ik', weights, blocks(len(x)))
            samples = diff[sap] + err
            cboot = (samples @ np.column_stack([xx[sap], yy[sap]]))/samples.sum(1)[:, None]
            lo, hi = np.quantile(cboot, [.025, .975], axis=0)
            dis = np.linalg.norm(pos-c, axis=1)
            alt = np.linalg.norm(pos-center(diff, radius<2.5), axis=1)
            out.append(dict(btjd=mid, n=on.sum(), excess_e_s=diff[sap].sum(),
                            median_off_pixel_e_s=np.median(diff[radius > 3.5]),
                            center_x=c[0], center_y=c[1], x025=lo[0], x975=hi[0],
                            y025=lo[1], y975=hi[1], dist_tic=dis[0], dist_neighbor=dis[1],
                            wide_dist_tic=alt[0], wide_dist_neighbor=alt[1],
                            pixel_r=np.corrcoef(prediction[sap.ravel()], diff[sap])[0, 1]))
    pd.DataFrame(out).to_csv(HERE/'pixels.csv', index=False, float_format='%.10g')
    return pos, images


def eligible(t):
    chunks = np.split(np.arange(len(t)), np.flatnonzero(np.diff(t)>.01)+1)
    return np.concatenate([a[60:-60] for a in chunks if len(a)>=150])


def phase(t, y, freq, where):
    angle = 2*np.pi*freq*(t-t[0])
    design = np.column_stack([np.ones(len(t)), np.cos(angle), np.sin(angle)])
    keep = np.ones(len(t), dtype=bool)
    for _ in range(3):
        b = np.linalg.lstsq(design[keep], y[keep], rcond=None)[0]
        r = y-design@b
        keep = abs(r) < 4*1.4826*np.median(abs(r-np.median(r)))
    minimum = np.arctan2(b[2], b[1])/(2*np.pi)+.5
    return ((where-t[0])*freq-minimum)%1, np.hypot(*b[1:])


def phase_test(data):
    rng = np.random.default_rng(SEED)
    results = []
    for name in ['PDC', 'SAP']:
        n = sum(len(i[name][0]) for i in data)
        sim = np.zeros((2, DRAWS), dtype=complex)
        shifted = np.zeros_like(sim)
        measured = np.zeros(2, dtype=complex)
        for i in data:
            p, allowed = i[name]
            if not len(p):
                continue
            phases = rng.choice(allowed, (DRAWS, len(p)))
            offset = rng.uniform(size=DRAWS)
            for j in range(2):
                a = 2j*np.pi*(j+1)
                measured[j] += np.exp(a*p).sum()
                sim[j] += np.exp(a*phases).sum(axis=1)
                shifted[j] += np.exp(a*offset)*np.exp(a*p).sum()
        reference = np.max(abs(measured))
        results.append(dict(reduction=name, n=n, R1=abs(measured[0])/n, R2=abs(measured[1])/n,
                            any_harmonic_exceeds=int((np.max(abs(sim), axis=0)>=reference).sum()),
                            sector_phase_shift_exceeds=int((np.max(abs(shifted), axis=0)>=reference).sum())))
    return results


def compare_epochs(frame):
    rng = np.random.default_rng(SEED)
    out = {}
    subsets = np.array(list(itertools.combinations(range(len(frame)), 8)))
    subset_time = frame.days.to_numpy()[subsets].sum(axis=1)
    for cut in ['all', 'above_4pct']:
        rates, counts, exposure, samples = [], [], [], []
        for group in [frame[frame.sector<=13], frame[frame.sector>13]]:
            counts.append(int(group[cut].sum()))
            exposure.append(float(group.days.sum()))
            rates.append(counts[-1]/exposure[-1])
            ids = rng.integers(len(group), size=(DRAWS, len(group)))
            samples.append(group[cut].to_numpy()[ids].sum(1)/group.days.to_numpy()[ids].sum(1))
        test = binomtest(counts[1], sum(counts), exposure[1]/sum(exposure))
        ci = np.array(test.proportion_ci())
        ratio_ci = ci/(1-ci)*exposure[0]/exposure[1]
        hits = frame[cut].to_numpy()[subsets].sum(axis=1)
        delta = hits/subset_time - (sum(counts)-hits)/(sum(exposure)-subset_time)
        n_extreme = int((abs(delta) >= abs(rates[1]-rates[0])-1e-12).sum())
        out[cut] = dict(counts=counts, days=exposure, rates=rates, ratio=rates[1]/rates[0],
                        exact_stationary_p=test.pvalue, ratio_exact_95=ratio_ci.tolist(),
                        permutation_exceeds=n_extreme, total_permutations=len(delta),
                        bootstrap_rate_difference_95=np.quantile(samples[1]-samples[0], [.025,.975]).tolist())
    return out


def audit(root):
    sectors = pd.read_csv(HERE.parent/'focus/sectors.csv').query('tic == @TIC')
    pulses = pd.read_csv(HERE.parent/'focus/pulses.csv')
    files = {int(fits.getheader(f)['SECTOR']):f for f in root.glob('*231090784*_lc.fits')}
    activity, tests, timing = [], [], []
    for sec in sectors.itertuples():
        d = fits.getdata(files[sec.sector], 1)
        m = good(d)
        t = d['TIME'][m]
        p, s = [relative(d[k][m]) for k in ['PDCSAP_FLUX','SAP_FLUX']]
        e = eligible(t)
        subset = pulses[pulses.sector == sec.sector]
        peaks = subset.btjd.to_numpy()
        fp = pulse_scan(t, -p, -s, sec.sector)
        test, phases = {}, {}
        row = dict(sector=sec.sector, days=len(e)/720, all=len(peaks),
                   above_4pct=int((subset.pdc_residual>=.04).sum()), inverted=len(fp))
        for k, y, freq in [('PDC',p,sec.pdc_peak_per_day), ('SAP',s,sec.sap_peak_per_day)]:
            ph, amp = phase(t,y,freq,np.concatenate([peaks,t[e]]))
            test[k] = ph[:len(peaks)], ph[len(peaks):]
            phases[k] = ph[:len(peaks)]
            row[k+'_amplitude'], row[k+'_days'] = amp, 1/freq
        activity.append(row)
        tests.append(test)
        for i, peak in enumerate(peaks):
            timing.append(dict(sector=sec.sector, btjd=peak, phase_pdc=phases['PDC'][i],
                               phase_sap=phases['SAP'][i]))
    frame = pd.DataFrame(activity)
    frame.to_csv(HERE/'activity.csv',index=False,float_format='%.9g')
    timing = pd.DataFrame(timing)
    timing.to_csv(HERE/'phases.csv',index=False,float_format='%.10g')
    return frame, timing, dict(seed=SEED, draws=DRAWS, test=phase_test(tests),
                               epoch=compare_epochs(frame), inverted=int(frame.inverted.sum()),
                               spearman_amp_rate=float(spearmanr(frame.PDC_amplitude, frame['all']/frame.days).statistic))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--focus',type=Path,default=Path('.cache/focus'))
    ap.add_argument('--cache',type=Path,default=Path('.cache/rotation'))
    args = ap.parse_args()
    frame, timing, summary = audit(args.focus)
    times = timing.query('sector==97').btjd.to_numpy()
    pos, images = pixel_audit(args.cache, times)
    summary['gaia_xy'] = pos.tolist()
    (HERE/'results.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(summary)


if __name__ == '__main__':
    main()
