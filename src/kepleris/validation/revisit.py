"""Fixed-epoch transit checks after masking pulses and estimating local rotational curvature."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from kepleris.preprocessing.curves import read,mad

def baseline_depth(u,y,core,side,order):
    keep=side.copy()
    for _ in range(3):
        if keep.sum()<20:
            return np.nan
        base=np.polyval(np.polyfit(u[keep],y[keep],order),u)
        err=y-base
        keep=side&(abs(err)<4*max(mad(err[keep]),1.e-12))
    return 1.e6*np.median(1-y[core]/base[core])

def main():
    p=argparse.ArgumentParser()
    p.add_argument('cache',type=Path)
    root=p.parse_args().cache
    ephem=pd.read_csv('research/focus/tce.csv')
    peaks=list(pd.read_csv('research/focus/pulses.csv').btjd)+[1520.426886]
    rows=[]
    for file in sorted(root.glob('*231090784*_lc.fits')):
        meta,(time,pdc,sap,*_)=read(file)
        clean=np.ones(len(time),bool)
        for peak in peaks:
            clean &= (time<peak-.04)|(time>peak+.12)
        for r in ephem.itertuples():
            if not time.min()<=r.mid_btjd<=time.max():
                continue
            u=(time-r.mid_btjd)*24/r.duration_h
            core=abs(u)<.5
            left=(u> -1.6)&(u<-.6)&clean
            right=(u<1.6)&(u>.6)&clean
            minimum=int(np.ceil(.5*30*r.duration_h))
            info=dict(run=r.run,tce=r.tce,sector=meta['segment'],cycle=r.cycle,
                      later=meta['segment']>int(r.run[1:]),mid=r.mid_btjd,archive_ppm=r.spoc_depth_ppm,
                      masked=(core&~clean).sum(),usable=(core&clean).sum(),left=left.sum(),right=right.sum())
            if min(info['usable'],left.sum(),right.sum())>=minimum:
                for col,y in [('pdc',pdc),('sap',sap)]:
                    for order in [1,2]:
                        info[col+str(order)]=baseline_depth(u,y,core&clean,left|right,order)
            rows.append(info)
    table=pd.DataFrame(rows)
    table.to_csv('results/revisit.csv',index=False,float_format='%.10g')
    for key,g in table.groupby(['run','tce']):
        good=g.dropna()
        later=good[good.later]
        print(key,len(g),len(good),len(later),round(later.pdc2.median(),2),
              len(good[good[['pdc1','pdc2','sap1','sap2']].min(axis=1)>.5*good.archive_ppm]))
if __name__=='__main__':
    main()
