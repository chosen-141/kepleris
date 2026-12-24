"""Inspect out-of-box modulation and evaluate all six TOI ephemerides."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from guard import ROOT, series, fixed, phase, binflux, mad
from diagnostics import save
from waves import model

BASE=Path(__file__).parent


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('cache',type=Path)
    parser.add_argument('--output',type=Path,default=BASE)
    a=parser.parse_args()
    cohort=pd.read_csv(ROOT/'cohort.csv').set_index('tic')
    main=pd.read_csv(a.output/'search.csv').set_index('tic')
    g=pd.read_csv(a.output/'guard.csv').set_index('tic')
    g=g.query('snr>=8 and contrast>=5 and covered>=3 and check_covered>=3 and check_pdc_z>=5 and check_sap_z>=5')
    toi=pd.read_csv(BASE/'toi.csv').set_index('tid')
    rows,catalogue=[],[]
    for tic in sorted(set(g.index)|set(toi.index)):
        for stage in ['search','check']:
            t,y,s=series(a.cache/cohort.loc[tic,stage],main.loc[tic])
            if tic in toi.index:
                k=toi.loc[tic]
                depth,z,zsap,n=fixed((t,y,s),k.pl_orbper,k.pl_tranmid-2457000,k.pl_trandurh)
                catalogue.append(dict(tic=tic,toi=k.toi,stage=stage,ppm=depth,pdc_z=z,sap_z=zsap,events=n))
            if tic not in g.index:
                continue
            p,e,d=g.loc[tic,['period','epoch','duration']]
            m=abs(phase(t,p,e))*24>.65*d
            u,v=binflux(t[m],y[m],10)
            f,power=LombScargle(u,np.clip(v,-5*mad(v),5*mad(v))).autopower(
                minimum_frequency=.4,maximum_frequency=10,samples_per_peak=10)
            period=1/f[power.argmax()]
            xx=np.column_stack([np.ones(len(t)),model(t,period)])
            keep=m.copy()
            for _ in range(3):
                fit=xx@np.linalg.lstsq(xx[keep],y[keep],rcond=None)[0]
                res=y-fit
                keep=m&(abs(res)<5*mad(res[m]))
            before=fixed((t,y,s),p,e,d)
            after=fixed((t,res,s),p,e,d)
            rows.append(dict(tic=tic,stage=stage,period=p,duration=d,outer_period=period,
                             ratio=p/period,outer_power=power.max(),modulation_ppm=np.ptp(fit),
                             depth_ppm=before[0],residual_ppm=after[0],residual_z=after[1]))
    save(rows,a.output/'guard_repeats.csv')
    save(catalogue,a.output/'toi_fixed.csv')


if __name__=='__main__':
    main()
