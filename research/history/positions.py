"""Position-only association to original MACHO field catalogues."""
from pathlib import Path
import os, gzip, numpy as np, pandas as pd
from common import catalog
H=Path(os.environ['H'])
def match(k):
    a=pd.read_csv(H/f'm{k}.gz',sep=';',header=None,usecols=[0,1,2,3,4],names=['field','tile','seq','ra','dec'])
    def ang(key):
        x=a[key].str.split(':',expand=True).astype(float)
        return x[0]+np.where(x[0]<0,-1,1)*(x[1]/60+x[2]/3600)
    a['x']=15*ang('ra');a['y']=ang('dec')
    rows=[]
    for n in ['LMC-ECL-14013','LMC-ECL-07352','SMC-ECL-02454','SMC-ECL-04686','SMC-ECL-05247']:
        r=catalog().loc['OGLE-'+n]
        dist=3600*np.hypot((a.x-r.ra)*np.cos(np.radians(r.dec)),a.y-r.dec)
        if dist.min()>3600:continue
        z=a.loc[dist.nsmallest(4).index].copy()
        z['sep']=dist.loc[z.index]
        z['name']=n
        z['ra_ogle']=r.ra;z['dec_ogle']=r.dec
        rows.append(z)
    return pd.concat(rows) if rows else pd.DataFrame()
if __name__=='__main__':
    d=pd.concat([match(k) for k in [206,212,3,23] if (H/f'm{k}.gz').exists()])
    d.to_csv('matches.csv',index=False,float_format='%.9g')
    print(d[['field','tile','seq','name','sep']].to_string(index=False))
