"""First-sector search and later-sector tests with frozen ephemerides."""
import argparse
import csv
import time
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.signal import find_peaks
import bottleneck as bn

from kepleris.preprocessing.curves import read, mad, flatten, binflux
from kepleris.transits.boxes import phase, search, refine

ROOT = Path(__file__).resolve().parent
NFREQ = 4600


def pulse_scan(t, y, s):
    peaks = []
    for ii in np.split(np.arange(len(t)), np.flatnonzero(np.diff(t) > .01)+1):
        if len(ii) < 150:
            continue
        u = t[ii]
        def residual(z):
            v = z[ii]/np.median(z[ii])
            return v-bn.move_median(np.pad(v, 60, mode='edge'), 121)[120:]
        a, b = residual(y), residual(s)
        sa, sb = mad(a), mad(b)
        for i in find_peaks(a, height=8*sa, distance=72)[0]:
            if i < 60 or i >= len(ii)-60:
                continue
            near = (abs(u-u[i]) < .007)
            if np.sum(near & (a > 4*sa) & (b > 4*sb)) >= 4:
                peaks.append((u[i], a[i], b[i]))
    return peaks


def rapid_period(t, y):
    u, b = binflux(t, y, 12)
    model = LombScargle(u, np.clip(b, -6*mad(b), 6*mad(b)))
    f, p = model.autopower(minimum_frequency=1/2.5, maximum_frequency=1/.12,
                           samples_per_peak=20)
    fine = f[p.argmax()] + np.linspace(-1, 1, 41)*(f[1]-f[0])
    return 1/fine[model.power(fine, method='cython').argmax()], p.max()


def template(t, y, period):
    # Global BTJD zero anchors both sectors. DFT bins 1, 2 and 3 model smooth rotation.
    bins = ((t/period % 1)*40).astype(int)
    curve = np.array([np.median(y[bins == k]) for k in range(40)])
    curve -= curve.mean()
    spectrum = np.fft.rfft(curve)
    spectrum[4:] = 0
    detail = curve - np.fft.irfft(spectrum, n=len(curve))
    score = np.std(detail)*np.sqrt(len(y)/40)/max(mad(y-curve[bins]), 1e-6)
    return curve, detail, score


def measure(t, y, period, epoch, duration):
    phi = phase(t, period, epoch)*24/duration
    inside, outside = abs(phi) < .5, (abs(phi) > .7) & (abs(phi) < 1.5)
    if min(inside.sum(), outside.sum()) < 4:
        return 0., 0., 0
    events = np.round((t[inside]-epoch)/period)
    covered = (np.unique(events, return_counts=True)[1] >= 4).sum()
    depth = np.median(y[outside])-np.median(y[inside])
    error = 1.2533*mad(y[outside])*np.sqrt(1/inside.sum()+1/outside.sum())
    return depth, depth/max(error, 1e-6), covered


def inspect(file, before=None):
    meta, (t, y, s, *_) = read(file)
    spikes = pulse_scan(t, y, s)
    peak = max(spikes, key=lambda r:r[1], default=(np.nan,)*3)
    out = dict(sector=meta['segment'], n=len(t), crowd=meta['crowd'], count=len(spikes),
               peak_btjd=peak[0], peak_pct=100*peak[1], sap_pct=100*peak[2])
    z = flatten(t, y, .6)
    direct = flatten(t, s, .6)
    rel = 1e6*(y/np.median(y)-1)
    if before is None:
        period, power = rapid_period(t, rel)
        full, fine, score = template(t, rel, period)
        out.update(rotation=period, power=power, detail=score, span=np.ptp(full))
        x, b = binflux(t, z, 10)
        pk, _ = search(x, b, NFREQ, .65, 12, (.5, .8, 1.2, 1.8, 2.5), 3)
        refined = refine(x, b, pk, NFREQ)
        out.update(contrast=pk['contrast'], bls_snr=pk['snr'], period=refined['period'],
                   duration=refined['duration'], epoch=refined['epoch'])
        ephem = out
    else:
        ephem, prior_file = before
        _, (u, a, *_) = read(prior_file)
        old, old_detail, _ = template(u, a, ephem['rotation'])
        full, fine, _ = template(t, rel, ephem['rotation'])
        out.update(r_full=np.corrcoef(full, old)[0, 1], r_detail=np.corrcoef(fine, old_detail)[0, 1])
    for k, v in [('pdc', z), ('sap', direct)]:
        m = np.isfinite(v)
        depth, ratio, covered = measure(t[m], v[m], ephem['period'], ephem['epoch'], ephem['duration'])
        out[k+'_ppm'] = depth
        out[k+'_z'] = ratio
        out['covered'] = covered
    return out, spikes


def run(cache, stage, out):
    out.mkdir(parents=True, exist_ok=True)
    prior = {} if stage == 'search' else pd.read_csv(out/'search.csv').set_index('tic').T.to_dict()
    path = out / (stage+'.csv')
    events = out / (stage+'_pulses.csv')
    done = set(pd.read_csv(path).tic) if path.exists() and path.stat().st_size else set()
    rows = list(csv.DictReader((ROOT/'cohort.csv').open()))
    with path.open('a') as f, events.open('a') as pf:
        writer = None
        for i, row in enumerate(rows):
            tic = int(row['tic'])
            if tic in done or not (cache/row[stage]).exists() or (stage == 'check' and tic not in prior):
                continue
            start = time.perf_counter()
            try:
                values, peaks = inspect(cache/row[stage], None if stage=='search' else
                                        (prior[tic], cache/row['search']))
            except ValueError as exc:
                print('FAILED', tic, exc, flush=True)
                continue
            record = dict(tic=tic, **{k:round(float(v), 9) if isinstance(v, (float,np.floating)) else int(v)
                                      for k,v in values.items()})
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=record.keys(), lineterminator='\n')
                if not f.tell():
                    writer.writeheader()
                if not pf.tell():
                    pf.write('tic,btjd,pdc_pct,sap_pct\n')
            writer.writerow(record)
            for t, y, s in peaks:
                pf.write(f'{tic},{t:.7f},{100*y:.5f},{100*s:.5f}\n')
            pf.flush()
            f.flush()
            print(i, tic, round(time.perf_counter()-start, 3), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("cache", type=Path)
    p.add_argument("stage", choices=['search', 'check'])
    p.add_argument("--output", type=Path, default=ROOT)
    a = p.parse_args()
    run(a.cache, a.stage, a.output)
    if a.stage == "check" and (a.output/"check.csv").stat().st_size:
        primary = pd.read_csv(a.output/"search.csv")
        held = pd.read_csv(a.output/"check.csv")
        joined = primary.merge(held, on="tic", suffixes=("_search","_check"))
        joined['dip_screen'] = (joined.bls_snr>=8)&(joined.contrast>=5)&(joined.covered_search>=3)
        joined['dip_repeat'] = (joined.dip_screen & (joined.covered_check>=3)
                                & (joined.pdc_z_check>=5) & (joined.sap_z_check>=5))
        ranked = primary[primary.power>=.15].nlargest(10, "detail")
        joined['wave_repeat'] = (joined.tic.isin(ranked.tic)&(joined.r_full>=.7)&(joined.r_detail>=.5))
        joined.to_csv(a.output/"joined.csv", index=False)
