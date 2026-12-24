"""TESS trapezoid injections on real out-of-phase windows and conditional timing drift."""
import numpy as np
import pandas as pd
from data import ROOT, TRIAL, cli, ensure, read
from fixed import windows, shifted
from timing import corrected, get_timing, local_fit


def trapezoid(t,center,width,step):
    # Average seven samples per exposure, 10% of the duration per ingress/egress.
    z = (t[:,None]-center)+step*np.arange(-3.,4.)[None,:]/7
    return np.clip((.5-abs(z)/width)/.1,0.,1.).mean(1)


def injections(groups,periods,offsets):
    p,e,h,depth = TRIAL
    wd = h/24
    rng = np.random.default_rng(28592)
    shift = rng.uniform(-p/2,p/2,20000)
    shift = shift[abs(shift)>3*wd]
    baseline,count = shifted(groups,TRIAL,shift)
    index = np.flatnonzero(count==11)[:1024]
    assert len(index)==1024
    threshold = pd.read_csv(ROOT/'power.csv').threshold.iloc[0]
    samples = rng.integers(len(periods),size=len(index))
    results = []
    for i,b in zip(index,samples):
        lines = []
        for a in groups:
            start = int(np.ceil((a.t[0]-e-shift[i])/p))
            stop = int(np.floor((a.t[-1]-e-shift[i])/p))
            for n in range(start,stop+1):
                center = e+n*p+shift[i]
                if not np.isfinite(a.estimate(center,wd)[0][0,0]):
                    continue
                l,r = a.t.searchsorted(center+np.array([-1.8,1.8])*wd)
                t = a.t[l:r]-center
                u = abs(t)/wd
                core = u<.5
                off = u>=.8
                # Reconstruct per-cadence flux from Window cumulative sums.
                values = np.diff(a.stats[l:r+1,3])
                drift = offsets[b]+(n-32)*(periods[b]-p)
                signals = np.column_stack([values,
                    values-depth*trapezoid(t,0.,wd,a.step),
                    values-depth*trapezoid(t,drift,wd,a.step)])
                line = np.polyfit(t[off],signals[off],1)
                lines.append(np.array([t[core].mean(),1])@line-signals[core].mean(0))
        value = np.mean(lines,axis=0)
        assert len(lines)==11 and abs(value[0]-baseline[i])<1e-3
        results.append(value)
    a = np.array(results)
    rows = []
    for i,label in enumerate(['no_injection','centered','timing_drift']):
        rows.append(dict(method=label,trials=len(a),injected_ppm=0 if i==0 else depth,
                         mean_response_ppm=(a[:,i]-a[:,0]).mean(),
                         threshold_ppm=threshold,recovered=(a[:,i]>threshold).sum()))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT/'injection.csv',float_format='%.9g',index=False)
    print(out)


if __name__=='__main__':
    args = cli()
    series = read(ensure(args.cache,args.full))
    draws = local_fit(corrected(series['LC'],get_timing(args.cache)))
    injections(windows(series['SPOC'],'trial'),*draws)
