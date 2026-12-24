"""Check total aperture and separately normalized bright core and rim depths."""
import numpy as np
import pandas as pd
from astropy.io import fits
from data import BANDS, ROOT, cli, ensure, mask
from fixed import fixed, Window


def aperture(paths):
    rows = []
    for _,path in paths:
        with fits.open(path) as f:
            assert f[0].header['KEPLERID']==6196457
            q = f[0].header['QUARTER']
            data = f[1].data
            t = data['TIME'].astype(float)
            step = np.nanmedian(np.diff(t))
            values = data['FLUX'][:,(f[2].data&2)>0].astype(float)
            keep = (data['QUALITY']==0)&np.isfinite(t+values.sum(1))
            t = t[keep]
            v = values[keep]
            med = np.median(v,axis=0)
            order = np.argsort(med)[::-1]
            n = np.searchsorted(np.cumsum(med[order]),.50*med.sum())+1
            core = v[:,order[:n]].sum(1)
            rim = v[:,order[n:]].sum(1)
            y = np.column_stack([core,rim,core+rim])
            y = 1e6*(y/np.median(y,axis=0)-1)
            for key,params in BANDS.items():
                m = mask(t,key)
                ev = fixed([Window(q,t[m],y[m,:2],step)],params)
                total = fixed([Window(q,t[m],y[m,1:],step)],params)
                for row in ev.dropna().itertuples():
                    rows.append(dict(quarter=q,signal=key,cycle=row.cycle,core_pixels=n,
                                     aperture_pixels=v.shape[1],core_fraction=med[order[:n]].sum()/med.sum(),
                                     core=row.depth,rim=row.sap,combined=total.sap[row.Index]))
    a = pd.DataFrame(rows)
    a.to_csv(ROOT/'aperture.csv',index=False,float_format='%.8g')
    print(a.groupby('signal')[['core','rim','combined']].agg(['size','mean','sem']).round(2))


if __name__=='__main__':
    args = cli()
    aperture(ensure(args.cache,args.full,manifest='pixels.csv'))
