"""Sensitivity of the three selected peak times to measuring the pulse shape."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from kepleris.validation.focus import good
from run import HERE


def clock_test(root):
    d = fits.getdata(next(root.glob('*s0097*231090784*_lc.fits')),1)
    m = good(d)
    t = d['TIME'][m]
    selected = pd.read_csv(HERE/'phases.csv').query('sector == 97').btjd.to_numpy()[:3]
    rows = []
    rng = np.random.default_rng(2026)
    for key in ['PDCSAP_FLUX', 'SAP_FLUX']:
        y = d[key][m].astype(float)
        peaks, trials = [], []
        for mid in selected:
            u = (t-mid)*1440
            on = abs(u)<19
            off = (abs(u)>36)&(abs(u)<104)
            base = np.polyval(np.polyfit(u[off],y[off],2),u)
            y0 = y[on]-base[on]
            w = np.maximum(y0,0)
            z = t[on]
            assert np.all(np.diff(z)<.0014)
            pts = [z[y0.argmax()]]
            for width in [3,5,7]:
                a = np.convolve(y0, np.ones(width)/width, mode='valid')
                pts.append(z[a.argmax()+width//2])
            pts.append(w@z/w.sum())
            peaks.append(pts)
            # Perturb the existing shape. This describes measurement sensitivity,
            # not a posterior for an unknown underlying flare peak.
            res = y[off]-base[off]
            left, right = res[:len(res)//2], res[len(res)//2:]
            starts = np.r_[np.arange(len(left)-2),len(left)+np.arange(len(right)-2)]
            ids = rng.choice(starts,(10000, (len(z)+2)//3))
            noise = res[(ids[:,:,None]+np.arange(3)).reshape(10000,-1)[:,:len(z)]]
            trials.append(z[(y0+noise).argmax(axis=1)])
        for method,p in zip(['raw','mean3','mean5','mean7','excess_centroid'],np.array(peaks).T):
            rows.append(dict(reduction=key,method=method,first=p[0],second=p[1],third=p[2],
                             mismatch_min=abs(p[2]-2*p[1]+p[0])*1440))
        jitter = abs(trials[0]-2*trials[1]+trials[2])*1440
        print(key, np.quantile(jitter, [.025,.50,.975]), (jitter<2.1).sum())
    return pd.DataFrame(rows)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--focus', type=Path, default=Path('.cache/focus'))
    data = clock_test(ap.parse_args().focus)
    print(data.to_string(index=False))
    data.to_csv(HERE/'timing.csv',index=False,float_format='%.11g')
