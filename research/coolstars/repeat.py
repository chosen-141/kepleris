"""Additional Sector 105 checks for three waves and a known planet."""
import argparse
from pathlib import Path

import pandas as pd
from scipy.ndimage import maximum_filter1d

from diagnostics import ROOT, TOI, data, save
from screen import measure, flatten, binflux, search
from waves import fit_two, measure as scan


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('cache', type=Path)
    parser.add_argument('--output', type=Path, default=ROOT)
    args = parser.parse_args()
    plan = pd.read_csv(ROOT/'cohort.csv').set_index('tic')
    periods = pd.read_csv(args.output/'waves.csv').query("product=='PDC' and subset=='all'").set_index('tic')
    rows, boxes = [], []
    for tic in [TOI, *periods.index]:
        _,lc,good,_ = data(args.cache/plan.loc[tic,'check'])
        ok = good & ~maximum_filter1d((lc['QUALITY'].astype(int)&(4096|32768))>0, size=121)
        t = lc['TIME'][ok]
        for product,key in [('PDC','PDCSAP_FLUX'),('SAP','SAP_FLUX')]:
            flux = lc[key][ok]
            if tic == TOI:
                z = flatten(t,flux,.6)
                x,y = binflux(t,z,10)
                peak,_ = search(x,y,4600,.65,12,(.5,.8,1.2,1.8,2.5),3)
                for p, epoch, hours in [(7.397216,1357.364688,1.3164962),
                                        (8.994696789,4179.917699672,1.03125)]:
                    depth,ratio,n = measure(t,z,p,epoch,hours)
                    boxes.append(dict(tic=tic,product=product,period=p,epoch=epoch,hours=hours,
                                      ppm=depth,z=ratio,events=n,peak_period=peak['period'],
                                      peak_snr=peak['snr']))
            else:
                p,q = periods.loc[tic,['primary','second']]
                joint = fit_two(t,flux,p,q)
                independent = scan(t,flux,p)
                rows.append(dict(tic=tic, product=product, primary=p, second=q, **joint,
                                 new_period=independent['second'], new_power=independent['power']))
    save(rows,args.output/'repeat.csv')
    save(boxes,args.output/'toi_check.csv')


if __name__ == '__main__':
    main()
