"""Synthetic completeness experiment only. No injected peaks enter the science tables."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from kepleris.validation.focus import good, pulse_scan, relative
from run import HERE, TIC, eligible

LEVELS = [.020, .030, .040, .060]
BATCHES = 25


def trials(root):
    rng = np.random.default_rng(29048)
    sectors = pd.read_csv(HERE.parent/'focus/sectors.csv').query('tic == @TIC')
    files = {int(fits.getheader(f)['SECTOR']):f for f in root.glob('*231090784*_lc.fits')}
    results = []
    for sec in sectors.itertuples():
        d = fits.getdata(files[sec.sector], 1)
        m = good(d)
        t = d['TIME'][m]
        p, s = [relative(d[k][m]) for k in ['PDCSAP_FLUX','SAP_FLUX']]
        eligible_t = t[eligible(t)]
        original = np.array([v['btjd'] for v in pulse_scan(t,p,s,sec.sector)])
        hits = np.zeros(len(LEVELS), dtype=int)
        for _ in range(BATCHES):
            times = []
            for amp in LEVELS:
                for _ in range(100):
                    mid = rng.choice(eligible_t)
                    if all(abs(mid-a)>.30 for a in times) and all(abs(mid-a)>.15 for a in original):
                        times.append(mid)
                        break
                else:
                    raise ValueError('Too few independent locations')
            fake = np.zeros_like(t)
            for mid, amp in zip(times,LEVELS):
                dt = (t-mid)*1440
                fake += amp*np.exp(np.minimum(dt/3,-dt/12))
            recovered = pulse_scan(t,p+fake,s+sec.crowdsap*fake,sec.sector)
            for k, mid in enumerate(times):
                hits[k] += any(abs(v['btjd']-mid)<.007 for v in recovered)
        for k, level in enumerate(LEVELS):
            results.append(dict(sector=sec.sector, amplitude=level, injections=BATCHES, recovered=hits[k]))
    return pd.DataFrame(results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--focus', type=Path, default=Path('.cache/focus'))
    df = trials(parser.parse_args().focus)
    df.to_csv(HERE/'recovery.csv', index=False)
    print(df.groupby([df.sector>13, 'amplitude'])[['injections','recovered']].sum())
