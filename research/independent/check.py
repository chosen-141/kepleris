"""A fixed Kepler ephemeris tested against independent TESS measurements."""
import argparse
from pathlib import Path
import itertools
import json

from astropy.io import fits
from astropy.timeseries import LombScargle
import numpy as np
import pandas as pd

from kepleris.validation.focus import good, collect, relative

ROOT = Path(__file__).resolve().parent
EPOCH = 133.50348 + 2454833 - 2457000
PERIOD = 5.546083089
DURATION = 2.56/24


def template(u):
    """Trapezoid of unit depth, 20% ingress and egress."""
    return np.clip((.5 - abs(u)/DURATION)/.2,0,1)


def phasefit(t, y, order=2):
    angle = 2*np.pi*((t-EPOCH)/PERIOD%1)
    dt = ((t-EPOCH+PERIOD/4)%(PERIOD/2))-PERIOD/4
    good_time = (abs(dt)>.10)&(abs(y-np.median(y))<30000)
    basis = [np.cos(j*angle) if i==0 else np.sin(j*angle) for j in (1,2,3) for i in (0,1)]
    basis += [((t-t.mean())/14)**j for j in range(order+1)]
    # Keep a common design matrix for the orbital terms and all selected modes.
    # Use 20-minute averages only to select frequencies.
    ids = ((t[good_time]-t[0])*72).astype(int)
    counts = np.bincount(ids)
    use = counts>=5
    def binned(a):
        return np.bincount(ids,weights=a[good_time])[use]/counts[use]
    time = binned(t)
    modes = []
    fits_by_count = {}
    for k in range(13):
        X = np.array(basis).T
        # Matrix is tall with few columns. Solve the small system via SVD.
        xm, ym = X[good_time], y[good_time]
        b = np.linalg.lstsq(xm.T@xm,xm.T@ym,rcond=1e-10)[0]
        residual = y-X@b
        if k in (0,4,8,12):
            fits_by_count[k] = (b[:6],residual)
        if k==12:
            break
        ls = LombScargle(time,binned(residual))
        freq,power = ls.autopower(minimum_frequency=.43,maximum_frequency=4,
                                  samples_per_peak=10)
        ok = abs(freq-3/PERIOD)>.03
        for prior in modes:
            ok &= abs(freq-prior)>.03
        f = freq[ok][np.argmax(power[ok])]
        modes.append(f)
        basis.extend([np.sin(2*np.pi*f*t),np.cos(2*np.pi*f*t)])
    return fits_by_count,modes


def local(t,y,secondary=False):
    epoch = EPOCH + (.5*PERIOD if secondary else 0)
    for n in range(int(np.ceil((t[0]-epoch)/PERIOD)),int(np.floor((t[-1]-epoch)/PERIOD))+1):
        center = epoch + n*PERIOD
        dt = t-center
        use = abs(dt)<.22
        u, v = dt[use], y[use]
        mask = abs(u)>.081
        if min(sum(u<-.081),sum(u>.081),sum(abs(u)<.05))<25:
            continue
        v = v-np.polyval(np.polyfit(u[mask],v[mask],1),u)
        w = template(u)
        yield n,center,u,v,-(w@v)/(w@w)


def summarize(x, rng):
    x = np.asarray(x)
    trial = rng.choice(x,size=(20000,len(x))).mean(axis=1)
    return dict(mean=float(x.mean()),se=float(x.std(ddof=1)/np.sqrt(len(x))),
                percentile95=np.quantile(trial,[.025,.975]).tolist())


def measure(files):
    data, events, folds, mode_rows = [], [], [], []
    for file in files:
        if '_lc.fits' not in file.name:
            continue
        with fits.open(file) as h:
            d = h[1].data
            sec = h[0].header['SECTOR']
            assert h[0].header['TICID']==158555987
            m = good(d)
            t = d['TIME'][m]
            for name,degree in [('PDCSAP',2),('PDCSAP',1),('SAP',2)]:
                y = relative(d[name+'_FLUX'][m])*1e6
                fits_by_count,modes = phasefit(t,y,degree)
                main = name=='PDCSAP' and degree==2
                if main:
                    mode_rows.append([sec]+modes)
                for count,(b,r) in fits_by_count.items():
                    row = dict(sector=sec,n=len(t),flux=name,degree=degree,modes=count,
                               crowd=h[1].header['CROWDSAP'])
                    row.update(dict(zip(['cos1','sin1','cos2','sin2','cos3','sin3'],b)))
                    for secondary in [False, True]:
                        values = []
                        for n,center,u,v,depth in local(t,r,secondary):
                            values.append(depth)
                            if main and count==8:
                                events.append(dict(sector=sec,secondary=int(secondary),cycle=n,
                                                   btjd=center,depth_ppm=depth))
                                if not secondary:
                                    folds.append((sec,u,v))
                        row['secondary' if secondary else 'depth'] = np.mean(values)
                    data.append(row)
    frame = pd.DataFrame(data)
    frame.to_csv(ROOT/'fits.csv',index=False,float_format='%.8g')
    pd.DataFrame(events).to_csv(ROOT/'events.csv',index=False,float_format='%.11g')
    pd.DataFrame(mode_rows,columns=['sector']+[f'f{i+1}' for i in range(12)]).to_csv(
        ROOT/'modes.csv',index=False,float_format='%.8g')
    rng = np.random.default_rng(1517)
    means = {}
    for mode in (0,4,8,12):
        a = frame.query('flux=="PDCSAP" and modes==@mode and degree==2')
        means[str(mode)] = {k:summarize(a[k],rng) for k in ['depth','secondary','cos1','sin1','cos2','sin2']}
    a = frame.query('flux=="PDCSAP" and modes==8 and degree==2')
    signs = np.array(list(itertools.product([-1,1],repeat=len(a))))
    reference = np.abs((signs*a.sin1.to_numpy()).mean(axis=1))
    tests = dict(modes=means,positive=int((a.sin1>0).sum()),
                 sign_draws=len(signs),sign_exceed=int((reference>=abs(a.sin1.mean())-1e-9).sum()))
    from scipy.stats import t as student
    half = student.ppf(.975,len(a)-1)*a.sin1.sem()
    tests["sine_t95"] = [a.sin1.mean()-half,a.sin1.mean()+half]
    tests["sine_leave_one_out"] = ((a.sin1.sum()-a.sin1)/(len(a)-1)).tolist()
    for group, subset in [("through55",a[a.sector<=55]),("after55",a[a.sector>55]),
                          ("sap",frame.query('flux=="SAP" and modes==8 and degree==2'))]:
        tests[group] = summarize(subset.sin1, rng)
    sh = np.arange(-60,61)/1440
    curves = []
    for sec,u,v in folds:
        w = template(u[None,:]-sh[:,None])
        curves.append(-(w@v)/np.sum(w*w,axis=1))
    # Fixed-duration matched-depth profile as a function of the centre shift.
    med = np.mean(curves,axis=0)
    tests['max_depth_offset_min'] = float(sh[np.argmax(med)]*1440)
    tests['max_depth_ppm'] = float(med.max())
    (ROOT/'summary.json').write_text(json.dumps(tests,indent=2,allow_nan=False)+'\n')
    print(frame.groupby(['flux','degree','modes'])[['depth','secondary','sin1','cos1','cos2','sin2']].mean().round(1))
    print(a[['sector','n','sin1','cos1','depth','secondary']].round(1))
    return a,folds


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--cache', type=Path, default=Path('.cache/independent'))
    paths = collect(parser.parse_args().cache, ROOT/'inputs.csv')
    frame,folds = measure(paths)
    from plot import plot
    plot(ROOT,frame,folds)
