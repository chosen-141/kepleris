"""Two high-amplitude events selected retrospectively from the holdout sectors."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from diagnostics import ROOT, data, save
from pixels import inspect


BASE = Path(__file__).parent
TIMES = {197960398:4222.6970175,124494465:4323.8849827}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('cache', type=Path)
    parser.add_argument('--output', type=Path, default=BASE)
    args=parser.parse_args()
    plan = pd.read_csv(ROOT/'cohort.csv').set_index('tic')
    cone = pd.read_csv(BASE/'fields.csv')
    rows,details,controls,profile = [],[],[],[]
    for tic,btjd in TIMES.items():
        lc=args.cache/plan.loc[tic,'check']
        stamp=lc.with_name(lc.name.replace('_lc.fits','_tp.fits'))
        stats,_=inspect(stamp,lc,btjd,tic,cone)
        details.extend(stats)
        key,a,m,_ = data(lc)
        x=(a['TIME']-btjd)*1440
        i=np.nanargmin(abs(x))
        assert m[i]
        for start in [40,60,90]:
            pre = m&(x>=-start-.1)&(x<=-11.9)
            r=dict(tic=tic,btjd=btjd,start=start,n_pre=pre.sum(),
                   flags=np.sum((a['QUALITY']!=0)&(abs(x)<=10.1)))
            for col in ['PDCSAP_FLUX','SAP_FLUX','SAP_BKG','POS_CORR1','POS_CORR2']:
                b=np.median(a[col][pre])
                z=a[col]-b
                r['delta_'+col]=z[i]
                if not col.endswith('FLUX'):
                    continue
                r[col+'_pct']=100*z[i]/b
                for end in [30,60,120]:
                    ok=m&(x>=-10.1)&(x<=end+.1)
                    r[col+f'_ED{end}_s']=np.trapezoid(z[ok]/b,x[ok])*60
                    r['gap_minutes']=np.diff(x[ok]).max()
                if start==60 and col=='PDCSAP_FLUX':
                    for j in np.flatnonzero(m&(x>=-30.1)&(x<=120.1)):
                        profile.append(dict(tic=tic,minutes=x[j],pct=100*z[j]/b))
            rows.append(r)
        for other,file in plan.check.items():
            if tic==other or file.split('-')[1]!=lc.name.split('-')[1]:
                continue
            with fits.open(args.cache/file) as h:
                if (h[0].header['CAMERA'],h[0].header['CCD'])!=key:
                    continue
                b=h[1].data
                j=b['CADENCENO']-a['CADENCENO'][i]
                good=(b['QUALITY']==0)&np.isfinite(b['SAP_FLUX'])
                on=good&(abs(j)<=1)
                pre=good&(j>=-30)&(j<=-6)
                if on.sum()>=2 and pre.sum()>=12:
                    v=b['SAP_FLUX'].astype(float)
                    controls.append(dict(tic=tic,other=other,pct=100*(np.median(v[on])/np.median(v[pre])-1)))
    for name,table in [('flares',rows),('differences',details),('controls',controls),('pulses',profile)]:
        save(table,args.output/(name+'.csv'))


if __name__=='__main__':
    main()
