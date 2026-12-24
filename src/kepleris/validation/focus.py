"""Reproduce the three-target TESS follow-up using the frozen MAST manifest."""
import argparse
import csv
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.timeseries import LombScargle
from astropy.wcs import WCS
from scipy.ndimage import median_filter
from scipy.signal import find_peaks

GIANT, ACTIVE, HOT = 144048277, 231090784, 369715879
FOCUS = [GIANT, ACTIVE, HOT]
EPOCHS = {1: 1341.9, 8: 1520.427, 93: 3848.875}
MAST = 'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/'


def records(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(path, data):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=data[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)


def collect(cache, manifest):
    """Fail on changed products. Do not combine two versions of a reduction."""
    cache.mkdir(parents=True, exist_ok=True)

    def get(row):
        f = cache / row['filename']
        if not f.exists():
            r = requests.get(MAST + f.name, timeout=120)
            r.raise_for_status()
            if hashlib.sha256(r.content).hexdigest() != row['sha256']:
                raise ValueError(f'Unexpected MAST response for {f.name}')
            tmp = f.with_suffix('.partial')
            tmp.write_bytes(r.content)
            tmp.replace(f)
        elif hashlib.sha256(f.read_bytes()).hexdigest() != row['sha256']:
            raise ValueError(f'Cached data differ from manifest for {f.name}')
        return f

    with ThreadPoolExecutor(2) as pool:
        return list(pool.map(get, records(manifest)))


def good(d):
    return ((d['QUALITY'] == 0) & np.isfinite(d['TIME']) &
            np.isfinite(d['PDCSAP_FLUX']) & np.isfinite(d['SAP_FLUX']))


def relative(x):
    return x.astype(float) / np.median(x) - 1


def scatter(y):
    return 1.4826 * np.median(np.abs(y - np.median(y)))


def pulse_scan(t, pdc, sap, sector):
    """Flag isolated positive peaks seen in two reductions. No probability implied."""
    out = []
    for idx in np.split(np.arange(len(t)), np.flatnonzero(np.diff(t) > .01) + 1):
        if len(idx) < 150:
            continue
        u = t[idx]
        y, x = [a[idx] - median_filter(a[idx], size=121, mode='nearest')
                for a in (pdc, sap)]
        sig, noise = scatter(y), scatter(x)
        if min(sig, noise) <= 0:
            continue
        for k in find_peaks(y, height=8 * sig, distance=72)[0]:
            nearby = np.abs(u-u[k]) < .007
            if k < 60 or k >= len(u)-60 or (nearby & (y > 4*sig) & (x > 4*noise)).sum() < 4:
                continue
            out.append(dict(sector=sector, btjd=round(u[k], 7),
                            pdc_residual=round(y[k], 6), sap_residual=round(x[k], 6),
                            pdc_local_mad_scale=round(sig, 7)))
    return out


def stack_test(powers, draws=999, seed=417):
    """Search-max reference by translating each sector spectrum within 5/day bands."""
    rng = np.random.default_rng(seed)
    observed = powers.sum(0).max()
    blocks = powers.reshape(len(powers), -1, 2500)
    maxima = []
    for _ in range(draws):
        trial = sum(np.roll(p, rng.integers(p.shape[1]), axis=1) for p in blocks)
        maxima.append(trial.max())
    return dict(peak=float(observed), draws=draws,
                exceeds=int(np.count_nonzero(maxima >= observed)),
                null_q95=float(np.quantile(maxima, .95)))


def time_series(files, out):
    rows, pulses, active, spectra = [], [], [], {}
    for tic in FOCUS:
        freq = np.arange(5., 110., .002) if tic == HOT else np.arange(.04, 3., .0002)
        powers = []
        for (target, sector), f in sorted(files.items()):
            if target != tic:
                continue
            with fits.open(f) as h:
                d = h[1].data
                m = good(d)
                t = d['TIME'][m]
                pdc, sap = [relative(d[k][m]) for k in ('PDCSAP_FLUX', 'SAP_FLUX')]
                row = dict(tic=tic, sector=sector, n_clean=len(t),
                           start=round(t[0], 6), stop=round(t[-1], 6),
                           crowdsap=h[1].header['CROWDSAP'],
                           pdc_sd=round(pdc.std(), 7),
                           pdc_error_median=round(float(np.median(d['PDCSAP_FLUX_ERR'][m])
                                                       / np.median(d['PDCSAP_FLUX'][m])), 7))
                for name, x in [('pdc', pdc), ('sap', sap)]:
                    ls = LombScargle(t, x)
                    p = ls.power(freq)
                    i = p.argmax()
                    row[name+'_peak_per_day'] = round(freq[i], 5)
                    row[name+'_peak_power'] = round(p[i], 7)
                    if name == 'pdc':
                        powers.append(p * (len(t)/2))
                rows.append(row)
                if tic == ACTIVE:
                    pulses.extend(pulse_scan(t, pdc, sap, sector))
                    active.append((t, pdc, sap))
        spectra[tic] = (freq, np.array(powers))
    save(out/'sectors.csv', rows)
    save(out/'pulses.csv', pulses)
    return spectra, [np.concatenate(a) for a in zip(*active)]


def tce_checks(dvts, series):
    """Revisit all reported threshold crossings and covered repeats in the archive."""
    rows = []
    t, pdc, sap = series
    for f in dvts:
        with fits.open(f) as h:
            for i, ext in enumerate(h[1:-1], 1):
                hd = ext.header
                per, epoch, duration = hd['TPERIOD'], hd['TEPOCH'], hd['TDUR']/24
                for n in range(int(np.ceil((t.min()-epoch-duration/2)/per)),
                               int(np.floor((t.max()-epoch+duration/2)/per))+1):
                    mid = epoch + n*per
                    u = (t - mid)/duration
                    core = np.abs(u) < .5
                    left, right = (u > -1.5) & (u < -.6), (u > .6) & (u < 1.5)
                    near = np.abs(u) < 1.5
                    row = dict(run=f.name.split('-')[2], tce=i, period_d=round(per, 8),
                               epoch=round(epoch, 7), duration_h=round(24*duration, 4),
                               spoc_depth_ppm=round(hd['TDEPTH'], 1), spoc_n=hd['NTRANS'],
                               cycle=n, mid_btjd=round(mid, 6),
                               n_core=core.sum(), n_left=left.sum(), n_right=right.sum(),
                               pdc_depth_ppm='', sap_depth_ppm='', max_pdc_btjd='')
                    if min(core.sum(), left.sum(), right.sum()) >= 10:
                        for name, x in [('pdc', pdc), ('sap', sap)]:
                            baseline = .5*(np.median(x[left])+np.median(x[right]))
                            row[name+'_depth_ppm'] = round(1e6*(baseline-np.median(x[core])), 1)
                        row['max_pdc_btjd'] = round(t[near][pdc[near].argmax()], 7)
                    rows.append(row)
    return rows


def windows(d, center):
    dt = d['TIME'] - center
    m = good(d)
    left = m & (dt >= -.075) & (dt <= -.02)
    right = m & (dt >= .11) & (dt <= .165)
    on = m & (abs(dt) <= .008)
    if min(left.sum(), right.sum(), on.sum()) < 4:
        raise ValueError(f'Insufficient data near {center}')
    weight = -np.median(dt[left]) / (np.median(dt[right]) - np.median(dt[left]))

    def baseline(x):
        return (1-weight)*np.median(x[left], axis=0) + weight*np.median(x[right], axis=0)

    return on, baseline


def comparison(files):
    rows = []
    for (tic, sector), f in sorted(files.items()):
        if sector != 1 or tic in (GIANT, HOT):
            continue
        d = fits.getdata(f, 1)
        on, base = windows(d, EPOCHS[1])
        row = dict(tic=tic, n_clean=on.sum())
        for k in ['SAP_FLUX', 'PDCSAP_FLUX', 'SAP_BKG']:
            x = d[k]
            row[k+'_median_pct'] = round(100*(np.median(x[on])/base(x)-1), 5)
        rows.append(row)
    return rows


def pixels(lc, tp, tic, sector):
    with fits.open(tp) as h:
        d, cube = fits.getdata(lc, 1), h[1].data
        np.testing.assert_array_equal(d['CADENCENO'], cube['CADENCENO'])
        aperture = (h[2].data & 2) > 0
        g = cube['FLUX'].astype(float)
        sap = g[:, aperture].sum(axis=1)
        m = good(d)
        row = dict(tic=tic, sector=sector, aperture_size=int(aperture.sum()),
                   sap_agreement=float(np.corrcoef(sap[m], d['SAP_FLUX'][m])[0, 1]))
        if tic != ACTIVE:
            return row, None
        center = EPOCHS[sector]
        on, baseline = windows(d, center)
        ref = baseline(g)
        diff = np.mean(g[on], axis=0)-ref
        # Gaia DR3 positions at epoch 2016.0. Compare only at TESS spatial resolution.
        positions = WCS(h[2].header).all_world2pix(
            [[68.93979620521, -67.11445906764], [68.93421400618, -67.11360671991]], 0)
        y, x = np.indices(diff.shape)
        centroid = np.array([(z[aperture]*diff[aperture]).sum()/diff[aperture].sum()
                             for z in (x, y)])
        peak = np.flatnonzero(on)[np.argmax(d['PDCSAP_FLUX'][on])]
        flagged = (abs(d['TIME']-center) < .02) & (d['QUALITY'] != 0)
        row.update(peak_btjd=float(d['TIME'][peak]), n_clean=int(on.sum()),
                   flagged_btjd=d['TIME'][flagged].tolist(), flags=d['QUALITY'][flagged].tolist(),
                   image_r=float(np.corrcoef(ref[aperture], diff[aperture])[0, 1]),
                   diff_center=centroid.tolist(), target_xy=positions[0].tolist(),
                   neighbor_xy=positions[1].tolist(),
                   distance_px=np.linalg.norm(positions-centroid, axis=1).tolist())
        for k in ['SAP_FLUX', 'PDCSAP_FLUX', 'SAP_BKG', 'MOM_CENTR1',
                  'MOM_CENTR2', 'POS_CORR1', 'POS_CORR2']:
            a = d[k]
            row[k+'_median_change'] = float(np.median(a[on])-baseline(a))
            if k.endswith('FLUX'):
                row[k+'_peak_pct'] = float(100*(a[peak]/baseline(a)-1))
        return row, (d, diff, positions, centroid, aperture)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, default=Path('.cache/focus'))
    parser.add_argument('--out', type=Path, default=Path('research/focus'))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    paths = collect(args.cache, Path('research/focus/inputs.csv'))
    files, tp, dvts = {}, {}, []
    for f in paths:
        if f.name.endswith('dvt.fits'):
            dvts.append(f)
            continue
        h = fits.getheader(f)
        group = files if f.name.endswith('lc.fits') else tp
        group[h['TICID'], h['SECTOR']] = f

    spectra, series = time_series(files, args.out)
    save(args.out/'tce.csv', tce_checks(dvts, series))
    save(args.out/'comparison.csv', comparison(files))
    summary = {'ls_peak_per_day': {str(k): round(fr[p.sum(0).argmax()], 6)
                                   for k, (fr, p) in spectra.items()},
               'subdwarf_null': stack_test(spectra[HOT][1]), 'pixels': []}
    images = {}
    for (tic, sector), path in tp.items():
        row, image = pixels(files[tic, sector], path, tic, sector)
        summary['pixels'].append(row)
        if image is not None:
            images[sector] = image
    (args.out/'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False)+'\n')
    from kepleris.validation.focus_plots import plot
    plot(images, spectra, files, args.out, summary["subdwarf_null"]["null_q95"])


if __name__ == '__main__':
    main()
